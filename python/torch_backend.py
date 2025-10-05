# torch_backend.py

import torch
import numpy as np
from entropy_sgd import EntropySGD
from typing import Optional, List, Tuple


def dpred_torch(lnP, times, k_int, pep_map):
    eps = 1e-8
    exchange_mask = k_int >= 0
    D_res = torch.zeros(
        (k_int.shape[0], times.shape[0]), 
        dtype=lnP.dtype, 
        device=lnP.device
    )
    if torch.any(exchange_mask):
        valid_k_int = k_int[exchange_mask]
        valid_lnP = lnP[exchange_mask]
        valid_PF = torch.exp(valid_lnP)
        valid_k_obs = valid_k_int / (valid_PF + eps)
        valid_D_res = 1.0 - torch.exp(-valid_k_obs.unsqueeze(1) * times.unsqueeze(0))
        D_res[exchange_mask, :] = valid_D_res
    return pep_map @ D_res

def loss_fn_factory(lnP_param, dexpt_t, times_t, pep_map_t, k_int_t, harm_k=0.0, weights: Optional[torch.Tensor]=None):
    def loss_fn():
        D_pred = dpred_torch(lnP_param, times_t, k_int_t, pep_map_t)
        diff2 = (D_pred - dexpt_t)**2
        if weights is not None:
            diff2 = diff2 * weights
        rms = diff2.sum() / pep_map_t.shape[0]

        if harm_k > 0.0:
            active_mask = lnP_param.data >= 0
            active_lnP = lnP_param[active_mask]
            if len(active_lnP) > 2:
                harm = harm_k * torch.sum(
                    (active_lnP[:-2] - 2 * active_lnP[1:-1] + active_lnP[2:]) ** 2
                )
                return rms + harm
        return rms
    return loss_fn


def fit_pfact_torch(
    init_array, dexpt, times, pep_map, k_int, weights, bounds: List[Tuple[float, float]],
    harmonic_term=0.0,
    n_outer=4000, L=20, lr=1e-3, gamma=0.01, eta=1e-3,
    noise_scale=1.0, grad_clip_value=1.0, device="cpu"
):
    lnP_param = torch.nn.Parameter(
        torch.tensor(init_array, dtype=torch.float32, device=device)
    )
    dexpt_t = torch.tensor(dexpt, dtype=torch.float32, device=device)
    times_t = torch.tensor(times, dtype=torch.float32, device=device)
    k_int_t = torch.tensor(k_int, dtype=torch.float32, device=device)
    pep_map_t = torch.tensor(pep_map, dtype=torch.float32, device=device)
    weights_t = torch.tensor(weights, dtype=torch.float32, device=device) if weights is not None else None
    
    min_bounds_t = torch.tensor([b[0] for b in bounds], dtype=torch.float32, device=device)
    max_bounds_t = torch.tensor([b[1] for b in bounds], dtype=torch.float32, device=device)

    compute_loss = loss_fn_factory(
        lnP_param, dexpt_t, times_t, pep_map_t, k_int_t, harm_k=harmonic_term, weights=weights_t
    )

    opt = EntropySGD(
        [lnP_param], lr=lr, L=L, gamma=gamma, eta=eta, noise_scale=noise_scale
    )
    
    print("Starting Entropy-SGD optimization...")
    final_loss = None
    for epoch in range(n_outer):
        loss = opt.step(compute_loss, grad_clip_value=grad_clip_value, min_bounds=min_bounds_t, max_bounds=max_bounds_t)
        
        if loss is not None:
            final_loss = loss
            if np.isnan(final_loss):
                print(f"ERROR: Loss became NaN at epoch {epoch+1}. Halting optimization.")
                break
        
        if (epoch + 1) % 100 == 0 and final_loss is not None:
            print(f"Epoch {epoch+1}/{n_outer}, Loss: {final_loss:.6f}")
    
    class OptimizeResult:
        pass
    
    res = OptimizeResult()
    
    if final_loss is None or np.isnan(final_loss):
        print("Warning: Optimization resulted in NaN values. Returning initial parameters.")
        res.x = np.array(init_array, dtype=np.float64) 
        res.success = False
        res.message = "Optimization resulted in NaN"
    else:
        # --- CRITICAL FIX: Cast the output to np.float64 for Cython compatibility ---
        res.x = lnP_param.detach().cpu().numpy().astype(np.float64)
        res.success = True
        res.message = "Optimised with Entropy-SGD"

    res.fun = final_loss
    res.nit = n_outer
    res.nfev = n_outer * L
    res.status = 0 if res.success else -1
    return res