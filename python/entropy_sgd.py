# entropy_sgd.py
"""
Entropy-SGD Optimizer for PyTorch
==================================

Implementation of the Entropy-SGD algorithm from:
"Entropy-SGD: Biasing Gradient Descent into Wide Valleys"
Chaudhari et al., ICLR 2017

This optimizer uses Stochastic Gradient Langevin Dynamics (SGLD) to estimate
the local entropy gradient, biasing optimization toward flat minima that
generalize better.

MATHEMATICAL FOUNDATIONS
------------------------
The algorithm performs gradient descent on an augmented energy:
    E(x') = f(x') + (γ/2)||x' - x||²

Where:
    - f(x') is the loss function
    - (γ/2)||x' - x||² is a harmonic potential (virtual spring)
    - x is the anchor point (current parameters)
    - x' is the walker exploring the neighborhood

The gradient of this augmented energy is:
    ∇E(x') = ∇f(x') + γ(x' - x)

The SGLD update then performs:
    x' ← x' - η'·∇E(x') + √(η'ε)·𝒩(0,I)
       = x' - η'·[∇f(x') + γ(x' - x)] + noise
       = x' - η'·∇f(x') - η'·γ(x' - x) + noise
                          ^^^^^^^^^^^^^^^^ This is the pull-back force!
"""

import math
import torch
from torch.optim.optimizer import Optimizer


class EntropySGD(Optimizer):
    """
    Implements Entropy-SGD for optimizing non-convex functions.
    The default values have been tuned based on empirical results from
    HDX-MS protection factor fitting experiments.

    Arguments:
        params (iterable): Parameters to optimize
        lr (float): Outer learning rate η (default: 1.0)
        L (int): Number of Langevin iterations (default: 15)
        eta (float): SGLD step size η' (default: 0.5)
        gamma (float): Scope γ, controls exploration radius (default: 1e-5)
        alpha (float): EMA coefficient α for moving average (default: 0.75)
        momentum (float): Momentum for outer update (default: 0.0, disabled)
        weight_decay (float): L2 regularization (default: 0.0)
        noise_scale (float): Thermal noise multiplier ε (default: 1.0)
    """

    def __init__(
        self,
        params,
        lr: float = 1.0,
        L: int = 15,
        eta: float = 0.5,
        gamma: float = 1e-5,
        alpha: float = 0.75,
        momentum: float = 0.0,
        weight_decay: float = 0.0,
        noise_scale: float = 0.001,
    ):
        if lr < 0.0:
            raise ValueError(f"Invalid learning rate: {lr}")
        if L < 1:
            raise ValueError(f"Invalid Langevin iterations: {L} (must be ≥ 1)")
        if eta <= 0.0:
            raise ValueError(f"Invalid SGLD step size: {eta} (must be > 0)")
        if gamma < 0.0:
            raise ValueError(f"Invalid scope: {gamma} (must be ≥ 0)")
        if not 0.0 <= alpha < 1.0:
            raise ValueError(f"Invalid alpha: {alpha} (must be in [0, 1))")
        if not 0.0 <= momentum < 1.0:
            raise ValueError(f"Invalid momentum: {momentum} (must be in [0, 1))")

        defaults = dict(
            lr=lr,
            L=L,
            eta=eta,
            gamma=gamma,
            alpha=alpha,
            momentum=momentum,
            weight_decay=weight_decay,
            noise_scale=noise_scale,
        )
        super().__init__(params, defaults)

    @torch.no_grad()
    def step(self, loss_fn, grad_clip_value=0.0, min_bounds=None, max_bounds=None):
        
        if loss_fn is None:
            raise RuntimeError("EntropySGD requires a loss function closure")

        original_loss = None

        for group in self.param_groups:
            # ================================================================
            # Line 1: Initialize x', μ ← x
            # ================================================================
            x0_list = [p.data.clone() for p in group['params']]
            xi_list = [p.data.clone() for p in group['params']]
            mu_list = [p.data.clone() for p in group['params']]

            for p in group['params']:
                param_state = self.state[p]
                if 'momentum_buffer' not in param_state:
                    param_state['momentum_buffer'] = torch.zeros_like(p.data)

            # ================================================================
            # Lines 2-6: Inner SGLD Loop
            # ================================================================
            for iteration in range(group['L']):
                for p, xi in zip(group['params'], xi_list):
                    p.data.copy_(xi)

                for p in group['params']:
                    if p.grad is not None:
                        p.grad.detach_().zero_()

                with torch.enable_grad():
                    for p in group['params']:
                        p.requires_grad_(True)
                    loss = loss_fn()
                    loss.backward()

                if iteration == 0:
                    original_loss = loss.item()

                if grad_clip_value > 0:
                    torch.nn.utils.clip_grad_norm_(group['params'], grad_clip_value)

                # ============================================================
                # Lines 4-5: SGLD Update
                # ============================================================
                for j, p in enumerate(group['params']):
                    if p.grad is None:
                        continue
                    
                    grad_loss = p.grad.data.clone()
                    if group['weight_decay'] != 0:
                        grad_loss.add_(xi_list[j], alpha=group['weight_decay'])

                    sgld_grad = grad_loss.add(xi_list[j] - x0_list[j], alpha=group['gamma'])

                    noise = torch.randn_like(p.data).mul_(math.sqrt(group['eta']) * group['noise_scale'])

                    xi_list[j].add_(sgld_grad, alpha=-group['eta']).add_(noise)
                    if min_bounds is not None and max_bounds is not None:
                        torch.clamp(
                            xi_list[j],
                            min=min_bounds[j],
                            max=max_bounds[j],
                            out=xi_list[j]
                        )
                    
                    mu_list[j].mul_(1.0 - group['alpha']).add_(xi_list[j], alpha=group['alpha'])

            # ================================================================
            # Line 7: Outer Parameter Update
            # ================================================================
            for p, x0 in zip(group['params'], x0_list):
                p.data.copy_(x0)

            for i, p in enumerate(group['params']):
                entropy_grad = mu_list[i] - p.data
                
                buf = self.state[p]['momentum_buffer']
                if group['momentum'] > 0:
                    buf.mul_(group['momentum']).add_(entropy_grad)
                else:
                    buf.copy_(entropy_grad)
                
                p.data.add_(buf, alpha=group['lr'] * group['gamma'])

        return original_loss

    def get_gamma(self):
        """Get current gamma (scope) value from first param group."""
        return self.param_groups[0]['gamma']

    def set_gamma(self, new_gamma):
        """Set gamma for all parameter groups."""
        if new_gamma < 1e-12:
            new_gamma = 1e-12
        
        for group in self.param_groups:
            group['gamma'] = new_gamma