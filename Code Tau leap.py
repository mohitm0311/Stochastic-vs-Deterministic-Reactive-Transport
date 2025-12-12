# --- Stochastic τ-leap (SSA-like) vs Analytical in a spherical pellet ---

import numpy as np
import matplotlib.pyplot as plt

# ---------------- Parameters ----------------
Rp         = 1e-3          # pellet radius [m]
N          = 41            # shells 
D_eff      = 2.0e-6        # [m^2/s]
Phi        = 4             # Thiele modulus you want to compare against
k_react    = (Phi**2) * D_eff / Rp**2
Cs         = 1.0           # surface concentration [mol/m^3]

t_end      = 2             # total time [s]
M          = 20            # ensemble runs 
TARGET_MPC = 120           # target molecules per cell at Cs (noise level)

rng = np.random.default_rng(2025)

# ---------------- Grid & geometry ----------------
r_edges   = np.linspace(0.0, Rp, N+1)
r_centers = 0.5*(r_edges[:-1] + r_edges[1:])
V         = (4/3)*np.pi*(r_edges[1:]**3 - r_edges[:-1]**3)
A_faces   = 4*np.pi*r_edges**2
dx        = r_centers[1:] - r_centers[:-1]
dx_surf   = r_edges[-1] - r_centers[-1]

# ---------------- Stable dt (explicit) -------------
dr_min = (r_edges[1]-r_edges[0])
dt     = min(0.30*dr_min**2/D_eff, 0.25/k_react)
steps  = int(np.ceil(t_end/dt))
dt     = t_end/steps

# ---------------- Effective scale -----------------
# Choose NA_eff so each cell has ~TARGET_MPC molecules at Cs
NA_eff = TARGET_MPC / (Cs * V.mean())

def conc_to_counts(C):  return np.rint(np.maximum(0.0, C)*V*NA_eff).astype(np.int64)
def counts_to_conc(Nc): return Nc / (NA_eff * V)

# interior hop rates (per molecule)
hop_fwd = np.zeros(N-1)
hop_bwd = np.zeros(N-1)
for i in range(N-1):
    Aint = A_faces[i+1]
    hop_fwd[i] = D_eff*Aint/(dx[i]*V[i])
    hop_bwd[i] = D_eff*Aint/(dx[i]*V[i+1])

# surface Dirichlet via birth/death
A_s   = A_faces [-1]
birth = D_eff*A_s/dx_surf * (Cs*NA_eff)          # molecules/s into last cell
death = D_eff*A_s/(dx_surf*V[-1])                # (1/s) * N_last out

# --------------- τ-leap (one realization) ---------------
def run_one():
    Nc = conc_to_counts(np.full(N, Cs))
    for _ in range(steps):

        # reaction in each cell
        nR = rng.poisson(k_react*Nc*dt); nR = np.minimum(nR, Nc)

        # diffusion pairs
        nF = rng.poisson(hop_fwd * Nc[:-1] * dt); nF = np.minimum(nF, Nc[:-1])
        nB = rng.poisson(hop_bwd * Nc[1:]  * dt); nB = np.minimum(nB, Nc[1:])

        # boundary events
        nBirth = rng.poisson(birth*dt)
        nDeath = rng.poisson(death*Nc[-1]*dt); nDeath = min(nDeath, int(Nc[-1]))

        Nc -= nR
        Nc[:-1] -= nF; Nc[1:] += nF
        Nc[1:]  -= nB; Nc[:-1]+= nB
        Nc[-1]  += int(nBirth) - int(nDeath)
        Nc = np.maximum(Nc, 0)
    return Nc

# --------------- Run ensemble -----------------------------
allC = []
for _ in range(M):
    allC.append(counts_to_conc(run_one()))
allC  = np.vstack(allC)
Cbar  = allC.mean(axis=0)
Cstd  = allC.std(axis=0)

# --------------- Analytical curve -------------------------
def C_analytical(r):
    rho = r/Rp
    out = np.empty_like(rho)
    m   = rho > 1e-12
    out[m]  = (np.sinh(Phi*rho[m])/(rho[m]*np.sinh(Phi)))
    out[~m] = Phi/np.sinh(Phi)
    return Cs*out

Can = C_analytical(r_centers)

# --------------- Plot 1  -------------------
plt.figure(figsize=(8,6))
plt.plot(r_centers/Rp, Cbar/Cs, 'o-', lw=2, label=f'Stoch. τ-leap mean (M={M})')
plt.plot(r_centers/Rp, Can/Cs, 'r--', lw=2, label=f'Analytical (Φ={Phi:.2f})')
plt.xlabel(r'$r/R_p$'); plt.ylabel(r'$C/C_s$')
plt.title('SSA-like (τ-leap) vs Analytical in a Spherical Pellet')
plt.grid(True, alpha=0.35); plt.legend(); plt.tight_layout(); plt.show()

print(f"dt = {dt:.3e} s, steps = {steps}, NA_eff ≈ {NA_eff:.3e}")

# --------------- Plot 2: "OUTPERFORMANCE" PLOT -------------------
print("Generating Plot 2: Outperformance")

# Coefficient of Variation (CV) = Standard Deviation / Mean
CV = np.where(Cbar > 1e-9, Cstd / Cbar, 0)

plt.figure(figsize=(10, 7))
plt.plot(r_centers/Rp, CV, 'o-', lw=3, color='green')
plt.xlabel(r'$r/R_p$', fontsize=12)
plt.ylabel(r'Coefficient of Variation ($\sigma / \mu$)', fontsize=12)
plt.title('Stochastic "Outperformance": Relative Noise in Pellet', fontsize=14)
plt.grid(True, alpha=0.5); plt.tight_layout(); plt.show()

print(f"\nMax relative noise (CV) at center: {CV[0]:.2f} (or {CV[0]*100:.0f}%)")
print("Done.")
