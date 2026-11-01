"""Equivalent-circuit check for the divider bit test (Code S1).

DUT model: series resistance Rs in series with a parallel (C || Rp) block, i.e. a
leaky double-layer capacitance. No state-dependent resistance is included.
Divider: Vtop -- DUT -- MID -- Rlow -- GND, read as in the manuscript (Eq. 1).

Protocol (from Methods): write = D5 high for W ms (bit 1) or nothing (bit 0);
read 5 ms later with D5 high for 1 ms and nine ADC conversions (first discarded,
eight averaged); 600 ms rest before the next bit.
Assumptions not stated in the manuscript: ADC conversion time 104 us
(default Arduino ADC clock), conversions sampled 0.1 conversion periods after
start, pin output resistance and the A2 protection-diode clamp neglected.
"""
import math, json

VTOP, RLOW = 4.99, 10e3
T_CONV = 104e-6
READ_T = 1e-3
T_AFTER_WRITE = 5e-3
T_REST = 600e-3


def step(vc, vin, dt, rs, c, rp):
    """Exact update of Vc over dt for constant Vin."""
    rt = rs + RLOW
    if math.isinf(rp):
        vss, tau = vin, c * rt
    else:
        vss = vin * rp / (rp + rt)
        tau = c * rp * rt / (rp + rt)
    return vss + (vc - vss) * math.exp(-dt / tau)


def read(vc, rs, c, rp):
    """One 1 ms read pulse; returns (apparent R from 8 averaged conversions, Vc after)."""
    t_prev, vals = 0.0, []
    for k in range(1, 9):                      # conversions 2..9
        t = (k + 0.1) * T_CONV
        vc_k = step(vc, VTOP, t, rs, c, rp)
        vmid = (VTOP - vc_k) * RLOW / (rs + RLOW)
        vals.append(vmid)
    vmid = sum(vals) / len(vals)
    r_app = RLOW * (VTOP - vmid) / vmid
    return r_app, step(vc, VTOP, READ_T, rs, c, rp)


def bit(vc, write_s, rs, c, rp):
    """Write (None for bit 0), wait, read, rest. Returns (R_read, vc_after_rest)."""
    if write_s:
        vc = step(vc, VTOP, write_s, rs, c, rp)
        vc = step(vc, 0.0, T_AFTER_WRITE, rs, c, rp)
    else:
        vc = step(vc, 0.0, T_AFTER_WRITE, rs, c, rp)
    r, vc = read(vc, rs, c, rp)
    vc = step(vc, 0.0, T_REST, rs, c, rp)
    return r, vc


def levels(write_s, rs, c, rp):
    vc = 0.0
    for _ in range(30):                        # settle on repeated zeros
        r0, vc0 = bit(vc, None, rs, c, rp)
        vc = vc0
    r0, _ = bit(vc, None, rs, c, rp)
    r1, _ = bit(vc, write_s, rs, c, rp)
    return r0, r1


def recovery_ms(write_s, rs, c, rp, frac=0.10):
    """Non-disturbing probe: time after a write until apparent R is within 10% of rest."""
    vc = 0.0
    for _ in range(30):
        _, vc = bit(vc, None, rs, c, rp)
    r_rest, _ = read(vc, rs, c, rp)
    vc_w = step(vc, VTOP, write_s, rs, c, rp)
    t = 0.0
    while t < 5.0:
        t += 1e-3
        vc_t = step(vc_w, 0.0, t, rs, c, rp)
        r_t, _ = read(vc_t, rs, c, rp)
        if abs(r_t - r_rest) / r_rest <= frac:
            return t * 1e3, r_rest
    return float('nan'), r_rest


# Two hand-picked sets from a coarse grid scan (Rs 0.5-2 kOhm, Rp 0.3-2 kOhm,
# C 10-470 uF). They were NOT fitted to any device.
SETS = {
    "A": dict(rs=500.0, c=220e-6, rp=500.0),
    "B": dict(rs=1000.0, c=100e-6, rp=800.0),
    "L": dict(rs=1000.0, c=10e-6, rp=math.inf),   # lossless double layer (no leakage)
}

def parasitic_c_pf():
    """Parallel capacitance that would give the 100 kHz loop opening of each dry device
    that stayed open (Tables 6 and 7), taking the 5 Hz resistance as the parallel R.
    Two normalisations of the loop-opening metric bracket the answer."""
    dry = {3: (20, 1378), 4: (9, 1590), 5: (30, 2941), 7: (34, 1708),
           8: (3, 818), 9: (5, 255), 10: (12, 2476)}   # sample: (opening %, R5Hz ohm)
    w = 2 * math.pi * 100e3
    res = {}
    for k, (op, r) in dry.items():
        vals = []
        for norm in (2.0, math.pi ** 2 / 4):
            phi = math.asin(min(1.0, op / 100.0 / norm))
            vals.append(math.tan(phi) / (w * r) * 1e12)
        res[k] = [round(v, 1) for v in vals]
    return res


def geometric_c_pf(bore_mm=6.0, length_mm=30.0, eps_r=80.0):
    a = math.pi * (bore_mm * 1e-3 / 2) ** 2
    return 8.854e-12 * eps_r * a / (length_mm * 1e-3) * 1e12


if __name__ == "__main__":
    out = {}
    for name, p in SETS.items():
        rows = []
        for w_ms in (10, 30, 100, 300):
            r0, r1 = levels(w_ms * 1e-3, **p)
            rows.append((w_ms, r0, r1, r1 / r0))
        rec, rest = recovery_ms(0.1, **p)
        out[name] = dict(params=p, rows=rows, recovery_100ms_ms=rec, rest_R=rest)
    # plain resistor control (2.2 kohm, no capacitance): ratio must be 1.00
    r0 = RLOW * (VTOP - (VTOP * RLOW / (2200 + RLOW))) / (VTOP * RLOW / (2200 + RLOW))
    out["R2k2_apparent_R"] = r0
    out["parasitic_C_pF_by_sample"] = parasitic_c_pf()
    out["geometric_C_pF"] = geometric_c_pf()
    print(json.dumps(out, indent=1, default=lambda o: None if (isinstance(o, float) and math.isinf(o)) else o))
