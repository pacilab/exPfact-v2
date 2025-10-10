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

    The algorithm has two nested loops:
        1. Inner SGLD loop: Samples walker positions to estimate ⟨x'⟩
        2. Outer update: Moves parameters toward wider valleys

    Arguments:
        params (iterable): Parameters to optimize
        lr (float): Outer learning rate η (default: 1e-3)
        L (int): Number of Langevin iterations (default: 20)
        eta (float): SGLD step size η' (default: 1e-2)
        gamma (float): Scope γ, controls exploration radius (default: 1e-4)
        alpha (float): EMA coefficient α for moving average (default: 0.75)
        momentum (float): Momentum for outer update (default: 0.9)
        weight_decay (float): L2 regularization (default: 0.0)
        noise_scale (float): Thermal noise multiplier ε (default: 1.0)

    Paper Recommendations:
        - L ∈ [5, 20]: More iterations = better entropy estimate but slower
        - η' ∈ [0.1, 1.0]: Keep fixed, don't anneal (unlike outer LR)
        - ε ∈ [1e-4, 1e-3]: Controls thermal exploration
        - α = 0.75: Emphasizes later samples (burn-in effect)
        - γ: Start small (1e-4), increase over time (scoping)
    """

    def __init__(
        self,
        params,
        lr: float = 1e-3,
        L: int = 20,
        eta: float = 1e-2,
        gamma: float = 1e-4,
        alpha: float = 0.75,
        momentum: float = 0.9,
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
            # x₀: Anchor point (current parameters, stays fixed)
            x0_list = [p.data.clone() for p in group['params']]
            
            # x': Walker (explores neighborhood via SGLD)
            xi_list = [p.data.clone() for p in group['params']]
            
            # μ: Moving average of walker positions
            mu_list = [p.data.clone() for p in group['params']]

            # Initialize momentum buffers for outer update only
            for p in group['params']:
                param_state = self.state[p]
                if 'momentum_buffer' not in param_state:
                    param_state['momentum_buffer'] = torch.zeros_like(p.data)

            # ================================================================
            # Lines 2-6: Inner SGLD Loop
            # ================================================================
            for iteration in range(group['L']):
                # Position model at walker location for gradient computation
                for p, xi in zip(group['params'], xi_list):
                    p.data.copy_(xi)

                # Clear previous gradients
                for p in group['params']:
                    if p.grad is not None:
                        p.grad.detach_().zero_()

                # ============================================================
                # Line 3-4: Compute gradients at walker position
                # ============================================================
                with torch.enable_grad():
                    for p in group['params']:
                        p.requires_grad_(True)

                    loss = loss_fn()
                    loss.backward()

                if iteration == 0:
                    original_loss = loss.item()

                # Optional: Gradient clipping
                if grad_clip_value > 0:
                    torch.nn.utils.clip_grad_norm_(group['params'], grad_clip_value)

                # ============================================================
                # Lines 4-5: SGLD Update
                # ============================================================
                for j, p in enumerate(group['params']):
                    if p.grad is None:
                        continue

                    # ========================================================
                    # Line 4: Compute SGLD gradient
                    # ────────────────────────────────────────────────────────
                    # CRITICAL UNDERSTANDING: Gradient vs. Force
                    # 
                    # We're performing gradient descent on augmented energy:
                    #     E(x') = f(x') + (γ/2)||x' - x||²
                    # 
                    # The gradient is:
                    #     ∇E(x') = ∇f(x') + γ(x' - x)
                    # 
                    # Paper writes this as: dx' = ∇f(x') - γ(x - x')
                    # We write this as:     dx' = ∇f(x') + γ(x' - x)
                    # 
                    # These are IDENTICAL (just different notation).
                    # 
                    # The "push away" term γ(x' - x) becomes a "pull back"
                    # force when combined with -η' in the update:
                    #     x' ← x' - η'·[∇f(x') + γ(x' - x)]
                    #        = x' - η'·∇f(x') + η'·γ(x - x')
                    #                           ^^^^^^^^^^^^^ restoring force
                    # ========================================================

                    grad_loss = p.grad.data.clone()

                    # Add L2 regularization if specified
                    if group['weight_decay'] != 0:
                        grad_loss.add_(xi_list[j], alpha=group['weight_decay'])

                    # Add harmonic potential gradient: +γ(x' - x)
                    # This is the gradient of (γ/2)||x' - x||²
                    sgld_grad = grad_loss.add(
                        xi_list[j] - x0_list[j], 
                        alpha=group['gamma']
                    )

                    # ========================================================
                    # Line 5: Langevin Update (Pure SGLD, NO MOMENTUM)
                    # ────────────────────────────────────────────────────────
                    # x' ← x' - η'·dx' + √(η'ε)·𝒩(0,I)
                    # ========================================================

                    # Langevin thermal noise: √(η'ε)·𝒩(0,I)
                    noise = torch.randn_like(p.data).mul_(
                        math.sqrt(group['eta']) * group['noise_scale']
                    )

                    # SGLD update: x' ← x' - η'·dx' + noise
                    xi_list[j].add_(sgld_grad, alpha=-group['eta']).add_(noise)
                    if min_bounds is not None and max_bounds is not None:
                        torch.clamp(
                            xi_list[j],
                            min=min_bounds[j],
                            max=max_bounds[j],
                            out=xi_list[j]
                        )

                    # ========================================================
                    # Line 6: Update Exponential Moving Average
                    # ────────────────────────────────────────────────────────
                    # μ ← (1-α)μ + α·x'
                    # 
                    # α = 0.75 emphasizes recent samples (burn-in effect)
                    # This approximates: μ ≈ E[x'] over Gibbs distribution
                    # ========================================================
                    mu_list[j].mul_(1.0 - group['alpha']).add_(
                        xi_list[j], 
                        alpha=group['alpha']
                    )

            # ================================================================
            # Line 7: Outer Parameter Update
            # ================================================================

            # Restore model to anchor point before outer update
            for p, x0 in zip(group['params'], x0_list):
                p.data.copy_(x0)

            # Compute entropy gradient and apply update
            for i, p in enumerate(group['params']):
                # ============================================================
                # Entropy gradient: γ(x - μ)
                # ────────────────────────────────────────────────────────────
                # Paper Line 7: x ← x - η·γ·(x - μ)
                #             = x + η·γ·(μ - x)
                # 
                # The direction (μ - x) points toward the center of mass
                # of the Gibbs distribution, which favors wider valleys.
                # ============================================================
                entropy_grad = mu_list[i] - p.data

                # Apply momentum to outer update
                # (Paper allows momentum on Line 7, just not Line 5)
                buf = self.state[p]['momentum_buffer']
                buf.mul_(group['momentum']).add_(entropy_grad)

                # Outer update: x ← x + η·γ·momentum(μ - x)
                p.data.add_(buf, alpha=group['lr'] * group['gamma'])

        return original_loss

    def get_gamma(self):
        """Get current gamma (scope) value from first param group."""
        return self.param_groups[0]['gamma']

    def set_gamma(self, new_gamma):
        """
        Set gamma for all parameter groups.
        
        Useful for implementing scoping schedules:
            γ(t) = γ₀(1 + γ₁)ᵗ  (exponential)
            γ(t) = γ₀(1 - e⁻ᵗ/τ)  (saturating)
        
        Scoping allows the algorithm to explore coarsely initially,
        then refine the search as training progresses.
        
        Arguments:
            new_gamma (float): New scope parameter value (must be ≥ 0)
        """
        if new_gamma < 0:
            raise ValueError(f"Gamma must be non-negative, got {new_gamma}")
        for group in self.param_groups:
            group['gamma'] = new_gamma