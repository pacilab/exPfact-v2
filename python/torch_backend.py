# torch_backend.py
"""
PyTorch backend for ExPfact with Entropy-SGD optimization.
Supports multiple gamma scoping schedules for improved convergence.
"""

import torch
import numpy as np
from entropy_sgd import EntropySGD
from typing import Optional, List, Tuple
from logger import log

def dpred_torch(lnP, times, k_int, pep_map):
    eps = 1e-8
    exchange_mask = k_int >= 0
    D_res = torch.zeros((k_int.shape[0], times.shape[0]), dtype=lnP.dtype, device=lnP.device)
    if torch.any(exchange_mask):
        valid_k_int = k_int[exchange_mask]
        valid_lnP = lnP[exchange_mask]
        valid_PF = torch.exp(valid_lnP)
        valid_k_obs = valid_k_int / (valid_PF + eps)
        valid_D_res = 1.0 - torch.exp(-valid_k_obs.unsqueeze(1) * times.unsqueeze(0))
        D_res[exchange_mask, :] = valid_D_res
    return pep_map @ D_res

def loss_fn_factory(lnP_param, dexpt_t, times_t, pep_map_t, k_int_t, harm_k=0.0, weights: Optional[torch.Tensor]=None):
    """
    Build a closure that computes the loss for Entropy-SGD.

    NaN entries in *dexpt_t* (missing measurements) are masked out so
    they contribute zero to the loss and produce no gradient signal.
    The mask and the sanitised target tensor are computed once at
    factory time to avoid repeated work inside the training loop.
    """
    # Pre-compute a boolean mask for valid (non-NaN) observations and
    # replace NaN values with 0.0 so arithmetic never produces NaN.
    valid_mask = ~torch.isnan(dexpt_t)
    dexpt_clean = torch.where(valid_mask, dexpt_t, torch.zeros_like(dexpt_t))

    def loss_fn():
        D_pred = dpred_torch(lnP_param, times_t, k_int_t, pep_map_t)
        diff2 = (D_pred - dexpt_clean) ** 2
        if weights is not None:
            diff2 = diff2 * weights
        # Zero out contributions from missing observations
        diff2 = torch.where(valid_mask, diff2, torch.zeros_like(diff2))
        rms = diff2.sum() / pep_map_t.shape[0]
        if harm_k > 0.0:
            active_mask = lnP_param.data >= 0
            active_lnP = lnP_param[active_mask]
            if len(active_lnP) > 2:
                harm = harm_k * torch.sum((active_lnP[:-2] - 2*active_lnP[1:-1] + active_lnP[2:])**2)
                return rms + harm
        return rms
    return loss_fn

def fit_pfact_torch(
    init_array, dexpt, times, pep_map, k_int, weights, 
    bounds: List[Tuple[float, float]],
    harmonic_term=0.0,
    torch_opts: Optional[dict] = None
):
    """
    Fits protection factors using Entropy-SGD. Configuration is passed
    via the torch_opts dictionary, which supports nested gamma_scoping.
    """
    
    # --- 1. Set Defaults and Parse Options ---
    opts = torch_opts or {}
    n_outer, L, lr, eta = opts.get('n_outer', 4000), opts.get('L', 10), opts.get('lr', 1.0), opts.get('eta', 0.5)
    noise_scale, grad_clip_value, device = opts.get('noise_scale', 1.0), opts.get('grad_clip_value', 1.0), opts.get('device', 'cpu')
    
    # --- 2. Initialize Tensors ---
    lnP_param = torch.nn.Parameter(torch.tensor(init_array, dtype=torch.float32, device=device))
    dexpt_t = torch.tensor(dexpt, dtype=torch.float32, device=device)
    times_t = torch.tensor(times, dtype=torch.float32, device=device)
    k_int_t = torch.tensor(k_int, dtype=torch.float32, device=device)
    pep_map_t = torch.tensor(pep_map, dtype=torch.float32, device=device)
    weights_t = torch.tensor(weights, dtype=torch.float32, device=device) if weights is not None else None
    min_bounds_t = torch.tensor([b[0] for b in bounds], dtype=torch.float32, device=device)
    max_bounds_t = torch.tensor([b[1] for b in bounds], dtype=torch.float32, device=device)
    compute_loss = loss_fn_factory(lnP_param, dexpt_t, times_t, pep_map_t, k_int_t, harm_k=harmonic_term, weights=weights_t)
    
    # --- 3. Configure Gamma Schedule from Nested Dictionary ---
    initial_gamma = opts.get('gamma', 0.01) # Default for fixed gamma
    scoping_params = opts.get('gamma_scoping', {})
    schedule = scoping_params.get("schedule", "fixed")

    if schedule == "exponential":
        start_gamma, end_gamma = scoping_params.get("start", 1e-5), scoping_params.get("end", 1e-3)
        initial_gamma = start_gamma
    elif schedule == "saturating":
        gmax, tau_val = scoping_params.get("gamma_max", 1e-3), scoping_params.get("tau", n_outer / 5.0)
        initial_gamma = 0.0
    elif schedule == "hybrid":
        p1_gamma, p1_duration = scoping_params.get("phase1_gamma", 1e-6), scoping_params.get("phase1_duration", 1000)
        p2_gamma, trans_steps = scoping_params.get("phase2_gamma", 1e-5), scoping_params.get("transition_steps", 500)
        initial_gamma = p1_gamma

    # --- 4. Initialize Optimizer and Run ---
    opt = EntropySGD([lnP_param], lr=lr, L=L, gamma=initial_gamma, eta=eta, noise_scale=noise_scale)
    
    final_loss = None
    for epoch in range(n_outer):
        if schedule != "fixed":
            if schedule == "exponential":
                progress = epoch / (n_outer - 1) if n_outer > 1 else 1
                current_gamma = np.exp(np.log(start_gamma) + progress * (np.log(end_gamma) - np.log(start_gamma)))
            elif schedule == "saturating":
                current_gamma = gmax * (1.0 - np.exp(-epoch / tau_val))
            elif schedule == "hybrid":
                if epoch < p1_duration: current_gamma = p1_gamma
                elif epoch < p1_duration + trans_steps:
                    progress = (epoch - p1_duration) / trans_steps
                    cosine_factor = 0.5 * (1 - np.cos(np.pi * progress))
                    current_gamma = p1_gamma + cosine_factor * (p2_gamma - p1_gamma)
                else: current_gamma = p2_gamma
            opt.set_gamma(current_gamma)

        loss = opt.step(compute_loss, grad_clip_value=grad_clip_value, min_bounds=min_bounds_t, max_bounds=max_bounds_t)
        
        if loss is not None: final_loss = loss
        if np.isnan(final_loss):
            log.error(f"Loss became NaN at epoch {epoch+1}. Halting.")
            break
        
        if (epoch + 1) % 500 == 0: log.info(f"Epoch {epoch+1:4d}/{n_outer} | Loss: {final_loss:.6f} | γ: {opt.get_gamma():.2e}")

    # --- 5. Return Results ---
    class OptimizeResult: pass
    res = OptimizeResult()
    
    if final_loss is None or np.isnan(final_loss):
        log.warning("Optimization failed (NaN). Returning initial parameters.")
        res.x, res.success, res.message = np.array(init_array, dtype=np.float64), False, "Optimization resulted in NaN"
    else:
        log.info(f"✓ Optimization completed. Final loss: {final_loss:.6f}")
        res.x, res.success, res.message = lnP_param.detach().cpu().numpy().astype(np.float64), True, "Optimised with Entropy-SGD"
    
    res.fun, res.nit, res.nfev, res.status = final_loss, n_outer, n_outer * L, 0 if res.success else -1
    return res