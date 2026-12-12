#!/usr/bin/env python3
"""
Phase 1 Quantitative Biophysical & Pharmacokinetic Verification for OpenIslet Mega-Wave (MW-C3, MW-C4, MW-C5).
Read-only standalone calculation helper; pure stdlib.
"""
import math

print("=" * 78)
print("1. MW-C3 BIOPHYSICS: SECOND-PULSE DURABILITY (net2/net1) & OCR MARGIN")
print("=" * 78)

# Re-verify second-pulse carryover under physiological beta-cell shutoff lag tau_shutoff (min)
# Illustrative assumptions only. Veres 2019 (PMID:31068696) supplies qualitative context.
#   target1: L1=10.30, H1=49.30 (SI1=4.786), L2=6.64, H2=13.99 (SI2=2.107), net1=39.00, net2=7.35 -> net2/net1 = 0.1885
#   age1w3: assumed net2/net1 = 0.780 with the same L2_base and net1 as target1.
# Simple exact first-order cellular shutoff carryover into a 15-min Low2 washout window (Rule S8 / IIP-0029):
#   Mean excess secretion during Low2 of duration T_L2 = 15 min from step-down of net1 with time constant tau:
#   carryover_L2 = net1 * (tau / T_L2) * (1 - exp(-T_L2 / tau))
#   Also carryover into High2 (20 min) is negligible for tau <= 6 min (exp(-15/tau) small),
#   so effective L2_obs = L2_base + carryover_L2, H2_obs = H2_base + carryover_H2, SI2_obs = H2_obs / L2_obs.
def sim_si2_with_shutoff(L2_base, net1, net2_ratio, tau_min, T_L2=15.0, T_H2=20.0):
    net2 = net1 * net2_ratio
    H2_base = L2_base + net2
    if tau_min <= 0.0:
        return H2_base / L2_base, L2_base, H2_base
    c_L2 = net1 * (tau_min / T_L2) * (1.0 - math.exp(-T_L2 / tau_min))
    c_H2 = net1 * math.exp(-T_L2 / tau_min) * (tau_min / T_H2) * (1.0 - math.exp(-T_H2 / tau_min))
    L2_obs = L2_base + c_L2
    H2_obs = H2_base + c_H2
    return H2_obs / L2_obs, L2_obs, H2_obs

print("Second-pulse SI2 vs beta-cell shutoff time constant tau (T_L2=15 min, L2_base=6.64, net1=39.0):")
print(f"{'net2/net1':>10s} | {'tau=0m':>8s} | {'tau=1m':>8s} | {'tau=2m':>8s} | {'tau=3m':>8s} | {'tau=4m':>8s} | {'tau=5m':>8s}")
for r in [0.1885, 0.35, 0.50, 0.65, 0.78]:
    vals = [sim_si2_with_shutoff(6.64, 39.0, r, t)[0] for t in [0, 1, 2, 3, 4, 5]]
    print(f"{r:10.4f} | " + " | ".join(f"{v:7.3f}x" for v in vals))

# Compute minimum net2/net1 required to clear SI2 >= 2.0x at tau = 3.0 min (t50=2.08 min) and tau = 4.0 min (t50=2.77 min)
for tau in [2.0, 3.0, 4.0, 5.0]:
    # Need (L2_base + net2 + c_H2) / (L2_base + c_L2) >= 2.0 -> net2 >= L2_base + 2*c_L2 - c_H2
    T_L2, T_H2, L2_base, net1 = 15.0, 20.0, 6.64, 39.0
    c_L2 = net1 * (tau / T_L2) * (1.0 - math.exp(-T_L2 / tau))
    c_H2 = net1 * math.exp(-T_L2 / tau) * (tau / T_H2) * (1.0 - math.exp(-T_H2 / tau))
    r_min = (L2_base + 2.0 * c_L2 - c_H2) / net1
    print(f"  Min net2/net1 for SI2 >= 2.0x at tau={tau:.1f} min (t50={tau*math.log(2):.2f} min): {r_min:.3f}")

# OCR budget check against GY-020 / GY-028 / Gate Resp-1:
ocr_pure_cap = 3.9547   # pmol/(min*IEQ)
ocr_whole_cap = 4.5479  # pmol/(min*IEQ)
lot_ocr_mult_cap = 1.097 # GY-028 / GY-034 / GATE-40/41/42 ceiling (+9.7% max basal OCR)
print(f"\nGate Resp-1 OCR Guardrails: pure={ocr_pure_cap}, whole={ocr_whole_cap} pmol/(min*IEQ), max lot OCR mult <= {lot_ocr_mult_cap:.3f}x (+9.7%)")
print("  -> Any MW-C3 protocol raising basal OCR > +9.7% without proportional IEQ/cm^2 dose reduction fails 15.0 mmHg worst-face O2 (GY-020/GY-028)!")

print("\n" + "=" * 78)
print("2. MW-C4 BIOPHYSICS: CCL22 & IL18BP WASHOUT, PLGA DEPOT MASS BALANCE, & SHIELD RO")
print("=" * 78)

# 2A. Exact Crank 1D slab diffusion washout from a 100 um (half-thickness L = 50 um) or 200 um (L = 100 um) cuff hydrogel
# For 1D slab of half-thickness L with open sink at +/-L:
# M(t)/M_inf = 1 - sum_{n=0}^inf (8 / ((2n+1)^2 pi^2)) * exp(-D * (2n+1)^2 * pi^2 * t / (4 L^2))
def crank_slab_t_frac(L_m, D_m2s, frac=0.90):
    # Bisection for t where released fraction == frac
    lo, hi = 0.0, 1e9
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        rem = 0.0
        for n in range(50):
            k = 2 * n + 1
            term = (8.0 / (k * k * math.pi * math.pi)) * math.exp(-D_m2s * k * k * math.pi * math.pi * mid / (4.0 * L_m * L_m))
            rem += term
            if term < 1e-14:
                break
        if 1.0 - rem < frac:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# Stokes-Einstein diffusivity in water at 37 C (eta = 0.691e-3 Pa*s), hydrogel hindrance factor ~0.5
kB = 1.380649e-23
T = 310.15
eta = 0.691e-3
# CCL22: 8.0 kDa, Rh ~ 1.55 nm; IL18BP (glycosylated ~38 kDa, Rh ~ 2.9 nm; unglycosylated 17.6 kDa Rh ~ 2.0 nm)
for name, mw_kda, rh_nm, hind in [
    ("CCL22 (8.0 kDa, naked in hydrogel)", 8.0, 1.55, 0.50),
    ("IL18BP (38 kDa glyc, naked in hydrogel)", 38.0, 2.90, 0.40),
    ("CCL22 + heparin affinity (R_eff=100x)", 8.0, 1.55, 0.50 / 100.0),
    ("IL18BP + heparin affinity (R_eff=50x)", 38.0, 2.90, 0.40 / 50.0),
]:
    D_water = kB * T / (6.0 * math.pi * eta * (rh_nm * 1e-9))
    D_gel = D_water * hind
    t50_100 = crank_slab_t_frac(50e-6, D_gel, 0.50)
    t90_100 = crank_slab_t_frac(50e-6, D_gel, 0.90)
    t90_200 = crank_slab_t_frac(100e-6, D_gel, 0.90)
    print(f"  {name:42s}: D_eff={D_gel:.2e} m^2/s | 100um t50={t50_100/60:.2f}m, t90={t90_100/60:.2f}m | 200um t90={t90_200/60:.2f}m")

# 2B. PLGA Microdepot steady-state mass balance (30-day controlled release, zero systemic immunosuppression!)
# Local interstitial clearance around pouch/omental cuff: Q_local = 3 to 15 L/day (matching GATE-40/41 R3P=3-12 L/d, R2=10-35 L/d)
# Target local peri-graft concentrations:
#   CCL22: 1.5 - 5.0 ng/mL (0.188 - 0.625 nM, PMID:40644632 Treg-optimal window 1.5 ng/mL)
#   IL18BP: 10 - 50 nM (25x - 125x Kd=0.4 nM -> 96.2% - 99.2% IL-18 neutralization; MW_glyc = 38 kDa -> 380 - 1,900 ng/mL)
# Systemic clearance: CL_sys_CCL22 ~ 50 L/d (8 kDa rapid renal), CL_sys_IL18BP ~ 3.5 L/d (tadekinig alfa SC/IV t1/2 ~ 33-40 h, Vd ~ 6-10 L)
print("\nPLGA 30-day Local Microdepot Mass Balance & Systemic Plasma Exposure:")
for name, c_loc_ng_ml, cl_loc_ld, days, cl_sys_ld, mw_kda in [
    ("CCL22 (1.5 ng/mL, R3P/R4 5 L/d)",   1.5,    5.0, 30, 50.0,  8.0),
    ("CCL22 (5.0 ng/mL, R2 20 L/d)",      5.0,   20.0, 30, 50.0,  8.0),
    ("IL18BP (10 nM=380 ng/mL, R3P/R4 5 L/d)", 380.0, 5.0, 21,  3.5, 38.0),
    ("IL18BP (25 nM=950 ng/mL, R3P/R4 5 L/d)", 950.0, 5.0, 21,  3.5, 38.0),
    ("IL18BP (10 nM=380 ng/mL, R2 20 L/d)",    380.0,20.0, 21,  3.5, 38.0),
]:
    rate_ug_day = c_loc_ng_ml * cl_loc_ld  # (ng/mL = ug/L) * L/d = ug/d
    total_mg = (rate_ug_day * days) / 1000.0 / 0.80  # 80% usable release efficiency
    c_sys_ng_ml = rate_ug_day / cl_sys_ld
    c_sys_nm = c_sys_ng_ml / mw_kda  # (ug/L) / (kDa = g/mol*1000) -> nM
    # Compare IL18BP systemic against endogenous human healthy serum IL-18BP (~2-5 ng/mL, ~0.05-0.13 nM) and clinical tadekinig (160 mg Q2D -> >1000 ng/mL)
    print(f"  {name:42s}: release={rate_ug_day:7.1f} ug/d | load={total_mg:6.2f} mg ({days}d) | C_sys={c_sys_ng_ml:6.1f} ng/mL ({c_sys_nm:5.2f} nM)")

# 2C. Islet-SHIELD Multi-Epitope Broadening Selectivity Cliff (GATE-36 / GY-035):
# At 300 mg SC Q28D, Cmax_free = 611.3188 nM. Total healthy-APC off-target RO cap <= 5.6%.
# If N independent specificities (e.g., 2 = DQ2.5-HIP11 + DQ8-InsB; 4 = +DR4-HIP + DR3-GAD65) are co-dosed at 300 mg each (or split):
print("\nIslet-SHIELD Multi-Specificity Off-Target APC RO Selectivity Cliff (Cmax=611.32 nM per mAb, cap <= 5.6%):")
cmax = 611.3188
for n_arms, desc in [(1, "Single Fab/mAb (300 mg)"), (2, "Bispecific Fab-KiH (150+150 mg equiv / 300 mg total)"), (3, "Trispecific / 2-mAb cocktail (+DR4-HIP)"), (4, "Quad-specific / 2-bispecific cocktail (+DR4 +DR3)")]:
    # Under additive/union healthy-APC occupancy across N distinct HLA-DR/DQ specificities sharing the 5.6% total cap:
    # 1 - (1 - ro_i)^N <= 0.056 -> ro_i <= 1 - (1 - 0.056)^(1/N)
    ro_per = 1.0 - (1.0 - 0.056) ** (1.0 / n_arms)
    # Using effective per-arm Cmax (if total 300 mg split across arms in a single IgG vs full 300 mg per extra mAb):
    c_per_same_dose = cmax / max(1, n_arms / 2.0) if n_arms > 2 else cmax  # adding a 2nd full 300 mg mAb doubles total mAb mass!
    kd_min_um_full = (cmax * (1.0 - ro_per) / ro_per) / 1000.0
    # Pan-allele HLA-DR4 blocker (Kd ~ 5 nM on empty/generic DR4):
    ro_pan = cmax / (cmax + 5.0) * 100.0
    print(f"  N={n_arms} ({desc:52s}): per-arm RO cap={ro_per*100:.2f}% -> req off-target Kd_L95 >= {kd_min_um_full:5.1f} uM (vs pan-allele 5nM RO={ro_pan:.1f}%!)")

print("\n" + "=" * 78)
print("3. MW-C5 BIOPHYSICS: ZWITTERIONIC COATING O2/INSULIN RESISTANCE VS TMTD 1.5mm SPHERE")
print("=" * 78)

# 3A. Compare Krogh/Fick O2 drop across:
# (i) 1.5 mm diameter (R = 750 um) TMTD-alginate sphere at 500k IEQ clinical dose & 0.60 packing fraction (1 IEQ/sphere = 1,472.6 mL, 2 IEQ/sphere = 736.3 mL; 25 mL at 0.60 packing -> ~59 IEQ/sphere)
# Exact steady-state spherical diffusion: delta_P = (V_O2 * R^2) / (6 * D_O2 * alpha)
D_O2_alg = 2.0e-5      # cm^2/s in 1.5% alginate at 37 C
alpha_O2 = 1.27e-9     # mol/(cm^3 * mmHg) (GY-028 KRBH physiological Bunsen solubility)
q_ieq = 3.9547e-12 / 60.0  # mol/(s * IEQ) (Gate Resp-1 pure-endocrine ceiling)
print("TMTD 1.5 mm Sphere Scaling Catch-22 (500,000 IEQ total clinical dose, P_ext = 40 mmHg):")
R_cm = 0.075  # 750 um radius = 1.5 mm diameter
V_sphere_mL = (4.0 / 3.0) * math.pi * (R_cm ** 3)  # 0.001767 mL
for ieq_per_sphere in [1, 2, 5, 10, 20]:
    n_spheres = 500_000 / ieq_per_sphere
    tot_vol_mL = n_spheres * V_sphere_mL / 0.60  # packed volume fraction 0.60
    rho_ieq_cm3 = ieq_per_sphere / V_sphere_mL
    V_O2 = rho_ieq_cm3 * q_ieq
    dP = (V_O2 * R_cm * R_cm) / (6.0 * D_O2_alg * alpha_O2)
    P_core = max(0.0, 40.0 - dP)
    print(f"  {ieq_per_sphere:2d} IEQ/sphere ({rho_ieq_cm3:7.0f} IEQ/mL): {n_spheres:7.0f} spheres | implant vol={tot_vol_mL:6.1f} mL | dP={dP:6.1f} mmHg | P_core={P_core:5.1f} mmHg")

# 3B. Thin zwitterionic exterior coating (3-5 um pCBMA/pSBMA) vs bare 100 um FBR collagen capsule on planar R2/R3P pouch (1,500 IEQ/cm^2 -> 750 IEQ/cm^2 per face)
flux_O2 = 750.0 * q_ieq  # mol/(cm^2 * s) per face at 1,500 IEQ/cm^2 bilayer
D_O2_water = 2.75e-5     # cm^2/s at 37 C
print("\nPlanar Pouch O2 Drop & Water-Equiv Diffusion Path (750 IEQ/cm^2 per face, Gate A-0b cap <= 5.0 um water-equiv):")
for label, h_um, d_rel in [
    ("3 um pCBMA/pSBMA zwitterionic (88% H2O, D=0.80*Dw)",  3.0, 0.80),
    ("5 um pCBMA/pSBMA zwitterionic (85% H2O, D=0.75*Dw)",  5.0, 0.75),
    ("10 um zwitterionic hydrogel   (85% H2O, D=0.75*Dw)", 10.0, 0.75),
    ("10 um Pirfenidone PLGA coating (D=0.40*Dw)",         10.0, 0.40),
    ("50 um mild FBR collagen capsule (D=0.35*Dw)",        50.0, 0.35),
    ("100 um moderate FBR capsule (D=0.30*Dw)",           100.0, 0.30),
]:
    h_cm = h_um * 1e-4
    h_weq_um = h_um / d_rel
    dP = flux_O2 * h_cm / (D_O2_water * d_rel * alpha_O2)
    print(f"  {label:52s}: h_weq={h_weq_um:6.2f} um | dP_O2={dP:5.2f} mmHg")
