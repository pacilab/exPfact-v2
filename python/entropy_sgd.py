import math
import torch
from torch.optim.optimizer import Optimizer

class EntropySGD(Optimizer):
    def __init__(
        self,
        params,
        lr: float = 1e-3,       # η (Outer learning rate)
        L: int = 20,            # L (Number of Langevin iterations)
        eta: float = 1e-2,      # η (Inner SGLD step size)
        gamma: float = 1e-4,    # γ (Scope / forcing term strength)
        alpha: float = 0.75,    # α (EMA decay for μ)
        momentum: float = 0.9,
        weight_decay: float = 0.0,
        noise_scale: float = 1.0,
    ):
        """
        Implements the Entropy-SGD algorithm as described in the paper
        "Entropy-SGD: biasing gradient descent into wide valleys".

        Args:
            lr (float): η - The learning rate for the outer parameter update.
            L (int): L - The number of inner-loop SGLD iterations.
            eta (float): η' - The step size for the inner-loop SGLD updates.
            gamma (float): γ - The 'scope' parameter, controlling the strength of the pull towards the initial point x.
            alpha (float): α - The decay rate for the exponential moving average of the SGLD samples.
                               A higher value gives more weight to recent samples.
            momentum (float): Momentum factor for the inner SGLD updates.
            weight_decay (float): Weight decay (L2 penalty) for the inner SGLD updates.
            noise_scale (float): Scaling factor for the SGLD noise term.
        """
        defaults = dict(
            lr=lr, L=L, eta=eta, gamma=gamma, alpha=alpha,
            momentum=momentum, weight_decay=weight_decay,
            noise_scale=noise_scale,
        )
        super().__init__(params, defaults)

    def step(self, loss_fn, grad_clip_value=0.0, min_bounds=None, max_bounds=None):
        if loss_fn is None:
            raise RuntimeError("EntropySGD requires a loss function closure")

        original_loss = None

        for group in self.param_groups:
            lr, L, eta, gamma, alpha, mom, wd, noise_s = (
                group['lr'], group['L'], group['eta'], group['gamma'],
                group['alpha'], group['momentum'], group['weight_decay'],
                group['noise_scale']
            )
            
            for p in group['params']:
                param_state = self.state[p]
                if 'momentum_buffer' not in param_state:
                    param_state['momentum_buffer'] = torch.zeros_like(p.data)
            
            x0_list = [p.data.clone() for p in group['params']]
            xi_list = [p.data.clone() for p in group['params']]
            mu_list = [p.data.clone() for p in group['params']]

            for i in range(L):
                xi_params_with_grad = [xi.clone().requires_grad_() for xi in xi_list]
                
                loss_val = loss_fn(xi_params_with_grad[0])
                loss_val.backward()
                
                if i == 0:
                    original_loss = loss_val.detach()

                for j, p in enumerate(group['params']):
                    g_sgld = xi_params_with_grad[j].grad
                    
                    if grad_clip_value > 0:
                        torch.nn.utils.clip_grad_norm_(g_sgld, grad_clip_value)

                    if wd != 0:
                        g_sgld.add_(xi_list[j], alpha=wd)
                    
                    g_sgld.add_(xi_list[j] - x0_list[j], alpha=gamma)
                    
                    v = self.state[p]['momentum_buffer']
                    v.mul_(mom).add_(g_sgld)

                    noise = torch.randn_like(p.data).mul_(math.sqrt(2.0 * eta) * noise_s)
                    xi_list[j].add_(v, alpha=-eta).add_(noise)
                    
                    if min_bounds is not None and max_bounds is not None:
                        torch.clamp(xi_list[j], min=min_bounds, max=max_bounds, out=xi_list[j])
                    
                    mu_list[j].mul_(1.0 - alpha).add_(xi_list[j], alpha=alpha)
            
            for i, p in enumerate(group['params']):
                update = (x0_list[i] - mu_list[i]) * gamma
                p.data.sub_(update, alpha=lr)

        return original_loss
