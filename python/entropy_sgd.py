# entropy_sgd.py

import math
import torch
from torch.optim.optimizer import Optimizer

class EntropySGD(Optimizer):
    def __init__(
        self,
        params,
        lr: float = 1e-3,       # η (Outer learning rate)
        L: int = 20,            # L (Number of Langevin iterations)
        eta: float = 1e-2,      # η' (Inner SGLD step size)
        gamma: float = 1e-4,    # γ (Scope / forcing term strength)
        alpha: float = 0.75,    # α (EMA decay for μ)
        momentum: float = 0.9,
        weight_decay: float = 0.0,
        noise_scale: float = 1.0,
    ):
        if lr < 0.0:
            raise ValueError(f"Invalid learning rate: {lr}")
        if L < 0:
            raise ValueError(f"Invalid number of Langevin iterations: {L}")

        defaults = dict(
            lr=lr, L=L, eta=eta, gamma=gamma, alpha=alpha,
            momentum=momentum, weight_decay=weight_decay,
            noise_scale=noise_scale,
        )
        super().__init__(params, defaults)

    @torch.no_grad()
    def step(self, loss_fn, grad_clip_value=0.0, min_bounds=None, max_bounds=None):
        if loss_fn is None:
            raise RuntimeError("EntropySGD requires a loss function closure")

        original_loss = None

        for group in self.param_groups:
            # --- Store initial parameters (x_t) and initialize walkers ---
            x0_list = [p.data.clone() for p in group['params']]
            xi_list = [p.data.clone() for p in group['params']]
            mu_list = [torch.zeros_like(p.data) for p in group['params']]

            # --- Initialize momentum buffers ---
            for p in group['params']:
                param_state = self.state[p]
                if 'momentum_buffer' not in param_state:
                    param_state['momentum_buffer'] = torch.zeros_like(p.data)

            # --- Inner SGLD Loop ---
            for i in range(group['L']):
                # Set model parameters to the current SGLD walker position
                for p, xi in zip(group['params'], xi_list):
                    p.data.copy_(xi)

                # Zero out previous gradients
                for p in group['params']:
                    if p.grad is not None:
                        p.grad.detach_().zero_()
                
                # Enable gradient computation for this step
                with torch.enable_grad():
                    # This is the key change: we must be in grad-enabled mode
                    # for the backward pass to work.
                    for p in group['params']:
                        p.requires_grad_(True)
                    
                    loss = loss_fn()
                    
                    # *** CRITICAL FIX: Compute gradients for the SGLD step ***
                    loss.backward()

                if i == 0:
                    original_loss = loss.item()

                if grad_clip_value > 0:
                    torch.nn.utils.clip_grad_norm_(group['params'], grad_clip_value)

                # Perform the SGLD update for each parameter
                for j, p in enumerate(group['params']):
                    if p.grad is None:
                        continue
                    
                    grad_loss = p.grad.data
                    
                    # Full SGLD gradient: ∇f(x') + γ(x' - x_t)
                    sgld_grad = grad_loss.clone()
                    if group['weight_decay'] != 0:
                        sgld_grad.add_(xi_list[j], alpha=group['weight_decay'])
                    sgld_grad.add_(xi_list[j] - x0_list[j], alpha=group['gamma'])
                    
                    # Update momentum
                    buf = self.state[p]['momentum_buffer']
                    buf.mul_(group['momentum']).add_(sgld_grad)
                    
                    # Update walker position: x' ← x' - η' * momentum + noise
                    noise = torch.randn_like(p.data).mul_(math.sqrt(group['eta']) * group['noise_scale'])
                    xi_list[j].add_(buf, alpha=-group['eta']).add_(noise)
                    
                    # Enforce bounds
                    if min_bounds is not None and max_bounds is not None:
                        torch.clamp(xi_list[j], min=min_bounds[j], max=max_bounds[j], out=xi_list[j])
                    
                    # Update exponential moving average of samples (μ)
                    if i == 0:
                        mu_list[j].copy_(xi_list[j])
                    else:
                        mu_list[j].mul_(1.0 - group['alpha']).add_(xi_list[j], alpha=group['alpha'])
            
            # --- Outer Parameter Update ---
            # Restore original parameters before the final update
            for p, x0 in zip(group['params'], x0_list):
                p.data.copy_(x0)

            # Update parameters: x_{t+1} ← x_t + ηγ(μ - x_t)
            for i, p in enumerate(group['params']):
                update_direction = (mu_list[i] - p.data)
                p.data.add_(update_direction, alpha=group['lr'] * group['gamma'])

        return original_loss