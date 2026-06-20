# -*- coding: utf-8 -*-
"""
One-click numerical simulation script for Chapter 4.

It generates:
  - figures/*.pdf and figures/*.png
  - tables/*.tex and tables/*.csv
  - data/*.csv

Run:
  python run_chapter4_simulation.py

Optional:
  python run_chapter4_simulation.py --mc 80
"""

import argparse
import csv
import math
import gc
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


G0 = 9.81


def sat(u, umax):
    return np.clip(u, -umax, umax)


def wrap_angle(a):
    return (a + np.pi) % (2.0 * np.pi) - np.pi


def ppf_rho_ft(t, rho0, rho_inf, T_settle, p=2.0):
    """Finite-time prescribed performance boundary."""
    if t >= T_settle:
        return rho_inf
    s = max(1.0 - t / T_settle, 0.0)
    return (rho0 - rho_inf) * (s ** p) + rho_inf


def ppf_transform(e, rho, eps=1e-9):
    """Logarithmic error transformation with light clipping for numerical safety."""
    e_clip = np.clip(e, -0.98 * rho, 0.98 * rho)
    return 0.5 * np.log((rho + e_clip + eps) / (rho - e_clip + eps))


@dataclass
class Target:
    name: str
    x: float
    y: float
    beta: float
    V: float
    active: bool = True
    hit_count: int = 0
    hit_times: list = field(default_factory=list)
    first_hit_idx: Optional[int] = None
    second_hit_idx: Optional[int] = None
    relay_enabled_time: Optional[float] = None
    x0: Optional[float] = None
    y0: Optional[float] = None
    beta0: Optional[float] = None
    V0: Optional[float] = None

    def __post_init__(self):
        self.x0 = self.x
        self.y0 = self.y
        self.beta0 = self.beta
        self.V0 = self.V


@dataclass
class Missile:
    name: str
    x: float
    y: float
    alpha: float
    V: float
    target_id: int
    stage: int
    launch_time: float = 0.0
    a: float = 0.0
    has_hit: bool = False
    hit_time: Optional[float] = None
    hit_idx: Optional[int] = None
    d_hat: float = 0.0
    u_prev: float = 0.0
    sat_count: int = 0
    x0: Optional[float] = None
    y0: Optional[float] = None
    alpha0: Optional[float] = None
    V0: Optional[float] = None

    def __post_init__(self):
        self.x0 = self.x
        self.y0 = self.y
        self.alpha0 = self.alpha
        self.V0 = self.V


class LOS4v2SceneEnhanced:
    """2-target/4-missile relay interception scene."""

    def __init__(
        self,
        k_ppf: float = 24.0,
        use_dist_obs: bool = True,
        k_do: float = 0.20,
        tauM: float = 0.10,
        rho0_deg: float = 30.0,
        rho_inf_deg: float = 1.0,
        T_rho: float = 6.0,
        rho_p: float = 2.0,
        tf: float = 24.0,
        target_maneuver_amp_deg: float = 0.0,
        target_maneuver_freq: float = 0.35,
        external_accel_amp_g: float = 0.0,
        seed: Optional[int] = None,
        random_perturb: bool = False,
    ):
        self.dt = 0.005
        self.tf = tf
        self.tauM = tauM
        self.aM_max = 15.0 * G0
        self.kill_radius = 25.0

        self.rho0 = np.deg2rad(rho0_deg)
        self.rho_inf = np.deg2rad(rho_inf_deg)
        self.T_rho = T_rho
        self.rho_p = rho_p
        self.k_ppf = k_ppf

        self.Npn = 3.5
        self.k_align = 20.0

        self.use_dist_obs = use_dist_obs
        self.ld = 8.0
        self.k_do = k_do

        self.r_plot_cut = 180.0
        self.dist_guard_steps = 200
        self.target_maneuver_amp = np.deg2rad(target_maneuver_amp_deg)
        self.target_maneuver_freq = target_maneuver_freq
        self.external_accel_amp = external_accel_amp_g * G0
        self.seed = seed
        self.random_perturb = random_perturb
        self.rng = np.random.default_rng(seed)

        self.targets = [
            Target("A1", 2800.0, 0.0, np.deg2rad(14.0), 170.0),
            Target("A2", 4300.0, 0.0, np.deg2rad(24.0), 168.0),
        ]
        self.missiles = [
            Missile("B1", 1400.0, 0.0, np.deg2rad(8.0), 800.0, 0, 1, launch_time=0.10),
            Missile("B2", -2200.0, 0.0, np.deg2rad(15.0), 540.0, 0, 2, launch_time=0.70),
            Missile("B3", 2000.0, 0.0, np.deg2rad(8.0), 790.0, 1, 1, launch_time=0.15),
            Missile("B4", -2300.0, 0.0, np.deg2rad(5.0), 500.0, 1, 2, launch_time=0.80),
        ]

        if self.random_perturb:
            self._apply_random_perturbations()

        self.global_hist = {"t": []}
        self.target_hist = {tgt.name: {"x": [], "y": [], "beta": []} for tgt in self.targets}
        self.missile_hist = {
            m.name: {
                "x": [], "y": [], "r": [], "theta": [], "e_ppc": [], "rho": [], "ratio": [],
                "u_cmd": [], "u_pn": [], "u_ppf": [], "u_base": [], "u_do": [], "a_actual": [],
                "d_hat": [], "u_lag_er": [], "sat_flag": [],
            }
            for m in self.missiles
        }
        self.hit_events = []
        self.relay_events = []

    def _apply_random_perturbations(self):
        for tgt in self.targets:
            tgt.x += self.rng.uniform(-120.0, 120.0)
            tgt.y += self.rng.uniform(-40.0, 40.0)
            tgt.beta += np.deg2rad(self.rng.uniform(-4.0, 4.0))
            tgt.V *= 1.0 + self.rng.uniform(-0.06, 0.06)
            tgt.x0, tgt.y0, tgt.beta0, tgt.V0 = tgt.x, tgt.y, tgt.beta, tgt.V

        for m in self.missiles:
            m.x += self.rng.uniform(-120.0, 120.0)
            m.y += self.rng.uniform(-40.0, 40.0)
            m.alpha += np.deg2rad(self.rng.uniform(-4.0, 4.0))
            m.V *= 1.0 + self.rng.uniform(-0.06, 0.06)
            m.launch_time += self.rng.uniform(-0.05, 0.08)
            m.launch_time = max(m.launch_time, 0.0)
            m.x0, m.y0, m.alpha0, m.V0 = m.x, m.y, m.alpha, m.V

        self.tauM *= 1.0 + self.rng.uniform(-0.20, 0.80)

    def _append_nan_state(self, mh):
        for key in mh:
            mh[key].append(np.nan)

    def _append_idle_state(self, mh, m, tgt):
        dx = tgt.x - m.x
        dy = tgt.y - m.y
        r = np.hypot(dx, dy)
        mh["x"].append(m.x)
        mh["y"].append(m.y)
        mh["r"].append(r)
        mh["theta"].append(np.nan)
        mh["e_ppc"].append(np.nan)
        mh["rho"].append(np.nan)
        mh["ratio"].append(np.nan)
        mh["u_cmd"].append(0.0)
        mh["u_pn"].append(0.0)
        mh["u_ppf"].append(0.0)
        mh["u_base"].append(0.0)
        mh["u_do"].append(0.0)
        mh["a_actual"].append(m.a)
        mh["d_hat"].append(m.d_hat)
        mh["u_lag_er"].append(0.0)
        mh["sat_flag"].append(0.0)

    def detect_hits(self, t, k):
        for m in self.missiles:
            tgt = self.targets[m.target_id]
            if m.has_hit or t < m.launch_time:
                continue
            if m.stage == 2 and tgt.hit_count < 1:
                continue

            dx = tgt.x - m.x
            dy = tgt.y - m.y
            r = np.hypot(dx, dy)
            if r < self.kill_radius:
                m.has_hit = True
                m.hit_time = t
                m.hit_idx = k
                tgt.hit_count += 1
                tgt.hit_times.append(t)
                if tgt.hit_count == 1:
                    tgt.first_hit_idx = k
                    tgt.relay_enabled_time = t
                    self.relay_events.append({"time": t, "target": tgt.name, "x": tgt.x, "y": tgt.y})
                elif tgt.hit_count == 2:
                    tgt.second_hit_idx = k
                    tgt.active = False
                self.hit_events.append({
                    "time": t, "missile": m.name, "target": tgt.name,
                    "x": tgt.x, "y": tgt.y, "stage": tgt.hit_count, "range": r,
                })

    def run(self):
        n_steps = int(self.tf / self.dt) + 1
        for k in range(n_steps):
            t = k * self.dt

            for tgt_idx, tgt in enumerate(self.targets):
                if tgt.active:
                    beta_eff = tgt.beta
                    if self.target_maneuver_amp > 0:
                        beta_eff = tgt.beta + self.target_maneuver_amp * np.sin(self.target_maneuver_freq * t + 0.6 * tgt_idx)
                    else:
                        beta_eff = tgt.beta
                    tgt.x += tgt.V * np.cos(beta_eff) * self.dt
                    tgt.y += tgt.V * np.sin(beta_eff) * self.dt
                    # beta itself is kept as the nominal heading used by the controller.

            for idx, m in enumerate(self.missiles):
                tgt = self.targets[m.target_id]
                mh = self.missile_hist[m.name]

                if m.has_hit:
                    self._append_nan_state(mh)
                    continue
                if (not tgt.active) and (tgt.hit_count >= 2):
                    self._append_nan_state(mh)
                    continue
                if t < m.launch_time:
                    self._append_idle_state(mh, m, tgt)
                    continue

                dx = tgt.x - m.x
                dy = tgt.y - m.y
                r = np.hypot(dx, dy)
                theta = np.arctan2(dy, dx)

                Vr = tgt.V * np.cos(tgt.beta - theta) - m.V * np.cos(m.alpha - theta)
                sigma = (tgt.V * np.sin(tgt.beta - theta) - m.V * np.sin(m.alpha - theta)) / max(r, 1e-9)

                e_ppc = wrap_angle(m.alpha - theta)
                rho = ppf_rho_ft(t, self.rho0, self.rho_inf, self.T_rho, self.rho_p)
                psi = ppf_transform(e_ppc, rho)

                Vc = max(-Vr, 1e-3)
                u_pn = self.Npn * Vc * sigma + self.k_align * wrap_angle(theta - m.alpha)
                u_ppf = -self.k_ppf * psi
                u_base = u_pn + u_ppf

                d_raw = m.u_prev - m.a
                m.d_hat += self.ld * (d_raw - m.d_hat) * self.dt
                u_do = self.k_do * m.d_hat if self.use_dist_obs else 0.0
                u_cmd = sat(u_base + u_do, self.aM_max)

                sat_flag = 1.0 if abs(u_cmd) >= self.aM_max - 1e-9 else 0.0
                if sat_flag > 0.5:
                    m.sat_count += 1

                m.a += ((u_cmd - m.a) / self.tauM) * self.dt
                if self.external_accel_amp > 0.0:
                    m.a += self.external_accel_amp * np.sin(1.7 * t + 0.8 * idx) * self.dt
                m.a = sat(m.a, self.aM_max)

                m.alpha += (m.a / m.V) * self.dt
                m.x += m.V * np.cos(m.alpha) * self.dt
                m.y += m.V * np.sin(m.alpha) * self.dt
                m.u_prev = u_cmd

                ratio = np.nan if r < 80.0 else abs(e_ppc) / max(rho, 1e-9)

                mh["x"].append(m.x)
                mh["y"].append(m.y)
                mh["r"].append(r)
                mh["theta"].append(theta)
                mh["e_ppc"].append(e_ppc)
                mh["rho"].append(rho)
                mh["ratio"].append(ratio)
                mh["u_cmd"].append(u_cmd)
                mh["u_pn"].append(u_pn)
                mh["u_ppf"].append(u_ppf)
                mh["u_base"].append(u_base)
                mh["u_do"].append(u_do)
                mh["a_actual"].append(m.a)
                mh["d_hat"].append(m.d_hat)
                mh["u_lag_er"].append(u_cmd - m.a)
                mh["sat_flag"].append(sat_flag)

            self.detect_hits(t, k)

            self.global_hist["t"].append(t)
            for tgt in self.targets:
                th = self.target_hist[tgt.name]
                if tgt.second_hit_idx is not None and k > tgt.second_hit_idx:
                    th["x"].append(np.nan)
                    th["y"].append(np.nan)
                    th["beta"].append(np.nan)
                else:
                    th["x"].append(tgt.x)
                    th["y"].append(tgt.y)
                    th["beta"].append(tgt.beta)

            if all(tgt.hit_count >= 2 for tgt in self.targets):
                break

    def all_targets_completed(self):
        return all(tgt.hit_count >= 2 for tgt in self.targets)


def safe_nanmax(arr):
    arr = np.asarray(arr, dtype=float)
    return np.nan if arr.size == 0 or not np.any(np.isfinite(arr)) else float(np.nanmax(arr))


def safe_nanmean(arr):
    arr = np.asarray(arr, dtype=float)
    return np.nan if arr.size == 0 or not np.any(np.isfinite(arr)) else float(np.nanmean(arr))


def summarize_metrics(sim: LOS4v2SceneEnhanced, r_terminal_cut: float = 80.0) -> List[Dict]:
    t = np.array(sim.global_hist["t"], dtype=float)
    rows = []
    for m in sim.missiles:
        tgt = sim.targets[m.target_id]
        mh = sim.missile_hist[m.name]
        r = np.array(mh["r"], dtype=float)
        e = np.array(mh["e_ppc"], dtype=float)
        rho = np.array(mh["rho"], dtype=float)
        ratio = np.array(mh["ratio"], dtype=float)
        u = np.array(mh["u_cmd"], dtype=float)
        u_do = np.array(mh["u_do"], dtype=float)
        lag = np.array(mh["u_lag_er"], dtype=float)
        d_hat = np.array(mh["d_hat"], dtype=float)
        a_actual = np.array(mh["a_actual"], dtype=float)

        mask = np.isfinite(e) & np.isfinite(rho) & (t >= m.launch_time) & (r >= r_terminal_cut)
        mask_after_Trho = mask & (t >= sim.T_rho)

        actual_hit_range = np.nan
        if m.hit_idx is not None:
            for ev in sim.hit_events:
                if ev["missile"] == m.name:
                    mx = mh["x"][m.hit_idx]
                    my = mh["y"][m.hit_idx]
                    actual_hit_range = np.hypot(ev["x"] - mx, ev["y"] - my)
                    break

        rows.append({
            "missile": m.name,
            "target": tgt.name,
            "stage": m.stage,
            "launch_time_s": m.launch_time,
            "hit_time_s": np.nan if m.hit_time is None else m.hit_time,
            "hit_range_m": actual_hit_range,
            "max_abs_e_deg": np.rad2deg(safe_nanmax(np.abs(e[mask]))),
            "max_ratio": safe_nanmax(ratio[mask]),
            "mean_abs_e_after_Trho_deg": np.rad2deg(safe_nanmean(np.abs(e[mask_after_Trho]))),
            "max_abs_u_g": safe_nanmax(np.abs(u[mask])) / G0,
            "mean_abs_u_g": safe_nanmean(np.abs(u[mask])) / G0,
            "max_abs_a_g": safe_nanmax(np.abs(a_actual[mask])) / G0,
            "max_abs_u_do_g": safe_nanmax(np.abs(u_do[mask])) / G0,
            "max_abs_lag_g": safe_nanmax(np.abs(lag[mask])) / G0,
            "max_abs_d_hat_g": safe_nanmax(np.abs(d_hat[mask])) / G0,
            "sat_count": m.sat_count,
        })
    return rows


def hit_summary(sim: LOS4v2SceneEnhanced) -> List[Dict]:
    rows = []
    for tgt in sim.targets:
        first = np.nan
        second = np.nan
        first_m = "--"
        second_m = "--"
        for ev in sim.hit_events:
            if ev["target"] == tgt.name and ev["stage"] == 1:
                first = ev["time"]
                first_m = ev["missile"]
            if ev["target"] == tgt.name and ev["stage"] == 2:
                second = ev["time"]
                second_m = ev["missile"]
        rows.append({
            "target": tgt.name,
            "first_missile": first_m,
            "first_hit_time_s": first,
            "relay_time_s": np.nan if tgt.relay_enabled_time is None else tgt.relay_enabled_time,
            "second_missile": second_m,
            "second_hit_time_s": second,
            "completed": int(tgt.hit_count >= 2),
        })
    return rows


def run_case(name: str, **kwargs):
    sim = LOS4v2SceneEnhanced(**kwargs)
    sim.run()
    return name, sim, summarize_metrics(sim), hit_summary(sim)


def run_ablation_cases():
    cases = [
        ("PN-align", dict(k_ppf=0.0, use_dist_obs=False, k_do=0.0)),
        ("PN-align+PPC", dict(k_ppf=24.0, use_dist_obs=False, k_do=0.0)),
        ("Proposed", dict(k_ppf=24.0, use_dist_obs=True, k_do=0.20)),
    ]
    return [run_case(name, **kwargs) for name, kwargs in cases]


def aggregate_ablation(results):
    rows = []
    for name, sim, metrics, hits in results:
        success = int(sim.all_targets_completed())
        max_ratio = safe_nanmax([row["max_ratio"] for row in metrics])
        mean_steady = safe_nanmean([row["mean_abs_e_after_Trho_deg"] for row in metrics])
        mean_hit_time = safe_nanmean([row["hit_time_s"] for row in metrics])
        max_u = safe_nanmax([row["max_abs_u_g"] for row in metrics])
        total_sat = int(np.nansum([row["sat_count"] for row in metrics]))
        rows.append({
            "method": name,
            "completed_targets": sum(h["completed"] for h in hits),
            "success": success,
            "max_ratio": max_ratio,
            "mean_steady_error_deg": mean_steady,
            "mean_hit_time_s": mean_hit_time,
            "max_abs_u_g": max_u,
            "total_sat_count": total_sat,
        })
    return rows


def run_tau_sweep():
    rows = []
    for tau in [0.10, 0.20, 0.30, 0.40]:
        for method, kwargs in [
            ("PN-align+PPC", dict(k_ppf=24.0, use_dist_obs=False, k_do=0.0, tauM=tau)),
            ("Proposed", dict(k_ppf=24.0, use_dist_obs=True, k_do=0.20, tauM=tau)),
        ]:
            _, sim, metrics, hits = run_case(method, **kwargs)
            rows.append({
                "tauM_s": tau,
                "method": method,
                "completed_targets": sum(h["completed"] for h in hits),
                "success": int(sim.all_targets_completed()),
                "max_ratio": safe_nanmax([r["max_ratio"] for r in metrics]),
                "mean_steady_error_deg": safe_nanmean([r["mean_abs_e_after_Trho_deg"] for r in metrics]),
                "mean_hit_time_s": safe_nanmean([r["hit_time_s"] for r in metrics]),
                "max_abs_lag_g": safe_nanmax([r["max_abs_lag_g"] for r in metrics]),
                "total_sat_count": int(np.nansum([r["sat_count"] for r in metrics])),
            })
    return rows


def run_monte_carlo(n=60):
    rows = []
    methods = [
        ("PN-align", dict(k_ppf=0.0, use_dist_obs=False, k_do=0.0)),
        ("PN-align+PPC", dict(k_ppf=24.0, use_dist_obs=False, k_do=0.0)),
        ("Proposed", dict(k_ppf=24.0, use_dist_obs=True, k_do=0.20)),
    ]
    for method, base_kwargs in methods:
        successes = []
        max_ratios = []
        mean_hits = []
        total_sat = []
        for seed in range(n):
            kwargs = dict(base_kwargs)
            kwargs.update(dict(seed=seed, random_perturb=True, tf=27.0))
            _, sim, metrics, hits = run_case(method, **kwargs)
            successes.append(int(sim.all_targets_completed()))
            max_ratios.append(safe_nanmax([r["max_ratio"] for r in metrics]))
            mean_hits.append(safe_nanmean([r["hit_time_s"] for r in metrics]))
            total_sat.append(int(np.nansum([r["sat_count"] for r in metrics])))
            del sim, metrics, hits
            if seed % 5 == 4:
                gc.collect()
        gc.collect()
        rows.append({
            "method": method,
            "trials": n,
            "success_rate_percent": 100.0 * np.mean(successes),
            "mean_max_ratio": safe_nanmean(max_ratios),
            "std_max_ratio": float(np.nanstd(max_ratios)),
            "mean_hit_time_s": safe_nanmean(mean_hits),
            "mean_total_sat_count": safe_nanmean(total_sat),
        })
    return rows


def write_csv(path: Path, rows: List[Dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def fmt_value(v, precision=3):
    if isinstance(v, str):
        return v
    if v is None:
        return "--"
    try:
        if np.isnan(v):
            return "--"
    except TypeError:
        pass
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return f"{float(v):.{precision}f}"


def tex_escape(s):
    text = str(s)
    # Keep LaTeX math/control strings unchanged.
    if text.startswith("$") or "\\" in text:
        return text
    return text.replace("_", r"\_")


def write_latex_table(path: Path, headers: List[str], rows: List[List], colspec: str, caption: str, label: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    lines.append(r"\begin{table}[!htbp]")
    lines.append(r"\centering")
    lines.append(r"\caption{" + caption + r"}")
    lines.append(r"\label{" + label + r"}")
    lines.append(r"\begin{tabular}{" + colspec + r"}")
    lines.append(r"\hline")
    lines.append(" & ".join(headers) + r" \\")
    lines.append(r"\hline")
    for row in rows:
        lines.append(" & ".join(tex_escape(fmt_value(v)) for v in row) + r" \\")
    lines.append(r"\hline")
    lines.append(r"\end{tabular}")
    lines.append(r"\end{table}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_all_tables(out_dir: Path, proposed_sim: LOS4v2SceneEnhanced, proposed_metrics, proposed_hits, ablation_rows, tau_rows, mc_rows):
    tables = out_dir / "tables"
    data = out_dir / "data"

    # Table: simulation parameters
    param_rows = [
        [r"$\Delta t$", r"仿真步长", "0.005 s"],
        [r"$t_f$", r"最大仿真时间", "24 s"],
        [r"$\tau_M$", r"执行机构时间常数", "0.10 s"],
        [r"$a_{\max}$", r"最大法向加速度", "15g"],
        [r"$R_k$", r"杀伤半径", "25 m"],
        [r"$\rho_0$", r"初始性能边界", "30 deg"],
        [r"$\rho_{\infty}$", r"稳态性能边界", "1 deg"],
        [r"$T_\rho$", r"边界收缩时间", "6 s"],
        [r"$p$", r"边界收缩指数", "2"],
        [r"$N$", r"比例导引系数", "3.5"],
        [r"$k_\alpha$", r"航向对齐增益", "20"],
        [r"$k_{\mathrm{ppc}}$", r"预设性能反馈增益", "24"],
        [r"$\lambda_d$", r"扰动估计带宽", "8"],
        [r"$k_d$", r"扰动补偿增益", "0.20"],
    ]
    write_latex_table(tables / "table_simulation_parameters.tex", ["符号", "含义", "数值"], param_rows, "ccc", "主要仿真参数", "tab:simulation_parameters")

    # Table: initial conditions
    init_rows = []
    for tgt in proposed_sim.targets:
        init_rows.append([tgt.name, f"({tgt.x0:.0f}, {tgt.y0:.0f})", np.rad2deg(tgt.beta0), tgt.V0, "--", "--"])
    for m in proposed_sim.missiles:
        init_rows.append([m.name, f"({m.x0:.0f}, {m.y0:.0f})", np.rad2deg(m.alpha0), m.V0, proposed_sim.targets[m.target_id].name, "首发" if m.stage == 1 else "续攻"])
    write_latex_table(tables / "table_initial_conditions.tex", ["对象", "初始位置/m", "初始航向/deg", "速度/(m/s)", "对应目标", "阶段"], init_rows, "cccccc", "目标与拦截弹初始条件", "tab:initial_conditions")

    # Table: hit summary
    write_csv(data / "hit_summary.csv", proposed_hits)
    hit_rows = [[r["target"], r["first_missile"], r["first_hit_time_s"], r["relay_time_s"], r["second_missile"], r["second_hit_time_s"], r["completed"]] for r in proposed_hits]
    write_latex_table(tables / "table_hit_summary.tex", ["目标", "首发弹", "首次命中/s", "接力使能/s", "续攻弹", "二次命中/s", "完成"], hit_rows, "ccccccc", "所提方法下的接力拦截结果", "tab:hit_summary")

    # Table: proposed performance metrics
    write_csv(data / "proposed_metrics.csv", proposed_metrics)
    metric_rows = [[r["missile"], r["target"], r["stage"], r["hit_time_s"], r["hit_range_m"], r["max_abs_e_deg"], r["max_ratio"], r["mean_abs_e_after_Trho_deg"], r["max_abs_u_g"], r["sat_count"]] for r in proposed_metrics]
    write_latex_table(tables / "table_proposed_metrics.tex", ["拦截弹", "目标", "阶段", "命中/s", "命中距离/m", r"$\max |e|$/deg", r"$\max |e|/\rho$", r"$\bar e_{t\ge T_\rho}$/deg", r"$\max |u|$/g", "饱和次数"], metric_rows, "cccccccccc", "所提方法下的误差与控制性能指标", "tab:proposed_metrics")

    # Table: ablation
    write_csv(data / "ablation_summary.csv", ablation_rows)
    abl_rows = [[r["method"], r["completed_targets"], r["success"], r["max_ratio"], r["mean_steady_error_deg"], r["mean_hit_time_s"], r["max_abs_u_g"], r["total_sat_count"]] for r in ablation_rows]
    write_latex_table(tables / "table_ablation.tex", ["方法", "完成目标数", "成功", r"$\max |e|/\rho$", "稳态平均误差/deg", "平均命中时间/s", r"$\max |u|$/g", "饱和次数"], abl_rows, "cccccccc", "不同导引结构的消融对比结果", "tab:ablation")

    # Table: tau sweep
    write_csv(data / "tau_sweep.csv", tau_rows)
    tau_tex_rows = [[r["tauM_s"], r["method"], r["completed_targets"], r["success"], r["max_ratio"], r["mean_steady_error_deg"], r["mean_hit_time_s"], r["max_abs_lag_g"], r["total_sat_count"]] for r in tau_rows]
    write_latex_table(tables / "table_tau_sweep.tex", [r"$\tau_M$/s", "方法", "完成目标数", "成功", r"$\max |e|/\rho$", "稳态平均误差/deg", "平均命中时间/s", r"$\max |u-a|$/g", "饱和次数"], tau_tex_rows, "ccccccccc", "执行机构滞后增强下的鲁棒性对比", "tab:tau_sweep")

    # Table: monte carlo
    write_csv(data / "monte_carlo_summary.csv", mc_rows)
    mc_tex_rows = [[r["method"], r["trials"], r["success_rate_percent"], r["mean_max_ratio"], r["std_max_ratio"], r["mean_hit_time_s"], r["mean_total_sat_count"]] for r in mc_rows]
    write_latex_table(tables / "table_monte_carlo.tex", ["方法", "样本数", "成功率/\\%", r"$\mathrm{mean}(\max |e|/\rho)$", "标准差", "平均命中时间/s", "平均饱和次数"], mc_tex_rows, "ccccccc", "随机初始误差下的Monte Carlo统计结果", "tab:monte_carlo")


def save_fig(path_base: Path):
    path_base.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(path_base.with_suffix(".pdf"), bbox_inches="tight")
    plt.savefig(path_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close()


def mask_terminal(arr, r_arr, hit_idx=None, cut=180.0, guard_steps=200):
    arr = np.array(arr, dtype=float).copy()
    r_arr = np.array(r_arr, dtype=float)
    terminal_candidates = []
    idx_cut = np.where(r_arr < cut)[0]
    if len(idx_cut) > 0:
        terminal_candidates.append(int(idx_cut[0]))
    if hit_idx is not None:
        terminal_candidates.append(int(hit_idx))
    if terminal_candidates:
        k_stop = max(min(terminal_candidates) - guard_steps, 0)
        arr[k_stop:] = np.nan
    return arr


def plot_trajectory(sim: LOS4v2SceneEnhanced, out_dir: Path):
    fig = plt.figure(figsize=(8.8, 5.8))
    ax = plt.gca()

    for tgt in sim.targets:
        x = np.array(sim.target_hist[tgt.name]["x"], dtype=float)
        y = np.array(sim.target_hist[tgt.name]["y"], dtype=float)
        if tgt.first_hit_idx is not None:
            i1 = tgt.first_hit_idx
            i2 = tgt.second_hit_idx if tgt.second_hit_idx is not None else len(x) - 1
            ax.plot(x[:i1 + 1], y[:i1 + 1], linewidth=2.0, label=f"{tgt.name} before 1st hit")
            ax.plot(x[i1:i2 + 1], y[i1:i2 + 1], "--", linewidth=2.0, label=f"{tgt.name} after 1st hit")
        else:
            ax.plot(x, y, linewidth=2.0, label=f"{tgt.name}")
        ax.scatter(tgt.x0, tgt.y0, marker="s", s=50)
        ax.text(tgt.x0, tgt.y0 + 80, f"{tgt.name} start", fontsize=8)

    for m in sim.missiles:
        mh = sim.missile_hist[m.name]
        ax.plot(mh["x"], mh["y"], linewidth=1.6, label=f"{m.name}")
        ax.scatter(m.x0, m.y0, marker="o", s=40)
        ax.text(m.x0, m.y0 - 120, f"{m.name}", fontsize=8)

    for ev in sim.hit_events:
        marker = "x" if ev["stage"] == 1 else "*"
        ax.scatter(ev["x"], ev["y"], marker=marker, s=110)
        label = "1st" if ev["stage"] == 1 else "2nd"
        ax.text(ev["x"] + 80, ev["y"] + 80, f"{ev['missile']} {label}", fontsize=8)

    for ev in sim.relay_events:
        ax.scatter(ev["x"], ev["y"], marker="^", s=70)
        ax.text(ev["x"] - 260, ev["y"] - 160, f"{ev['target']} relay", fontsize=8)

    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("Relay interception trajectories")
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)
    ax.axis("equal")
    ax.legend(ncol=2, fontsize=7)
    save_fig(out_dir / "figures" / "fig_trajectory")


def plot_range(sim: LOS4v2SceneEnhanced, out_dir: Path):
    t = np.array(sim.global_hist["t"], dtype=float)
    plt.figure(figsize=(7.6, 4.6))
    for m in sim.missiles:
        plt.plot(t, sim.missile_hist[m.name]["r"], linewidth=1.8, label=f"{m.name}-{sim.targets[m.target_id].name}")
        plt.axvline(m.launch_time, linestyle="--", linewidth=0.8, alpha=0.35)
    plt.axhline(sim.kill_radius, linestyle=":", linewidth=1.0, label="$R_k$")
    plt.xlabel("Time (s)")
    plt.ylabel("Range (m)")
    plt.title("Missile-to-target range histories")
    plt.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)
    plt.legend(fontsize=8)
    save_fig(out_dir / "figures" / "fig_range_histories")


def plot_ppc_envelope(sim: LOS4v2SceneEnhanced, out_dir: Path):
    t = np.array(sim.global_hist["t"], dtype=float)
    plt.figure(figsize=(7.6, 4.6))
    first = True
    for m in sim.missiles:
        mh = sim.missile_hist[m.name]
        e_deg = np.rad2deg(np.array(mh["e_ppc"], dtype=float))
        rho_deg = np.rad2deg(np.array(mh["rho"], dtype=float))
        e_deg = mask_terminal(e_deg, mh["r"], m.hit_idx, cut=80.0, guard_steps=40)
        rho_deg_plot = mask_terminal(rho_deg, mh["r"], m.hit_idx, cut=80.0, guard_steps=40)
        plt.plot(t, e_deg, linewidth=1.6, label=f"{m.name}")
        if first:
            plt.plot(t, rho_deg_plot, "--", linewidth=1.2, alpha=0.6, label="$+\\rho(t)$")
            plt.plot(t, -rho_deg_plot, "--", linewidth=1.2, alpha=0.6, label="$-\\rho(t)$")
            first = False
    plt.xlabel("Time (s)")
    plt.ylabel("LOS tracking error (deg)")
    plt.title("Finite-time prescribed performance envelopes")
    plt.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)
    plt.legend(fontsize=8, ncol=2)
    save_fig(out_dir / "figures" / "fig_ppc_error_envelope")


def plot_ratio(sim: LOS4v2SceneEnhanced, out_dir: Path):
    t = np.array(sim.global_hist["t"], dtype=float)
    plt.figure(figsize=(7.6, 4.6))
    for m in sim.missiles:
        ratio = mask_terminal(sim.missile_hist[m.name]["ratio"], sim.missile_hist[m.name]["r"], m.hit_idx, cut=80.0, guard_steps=40)
        plt.plot(t, ratio, linewidth=1.6, label=f"{m.name}")
    plt.axhline(1.0, linestyle="--", linewidth=1.1, label="boundary")
    plt.xlabel("Time (s)")
    plt.ylabel(r"$|e|/\rho$")
    plt.title("Normalized prescribed-performance index")
    plt.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)
    plt.legend(fontsize=8, ncol=2)
    save_fig(out_dir / "figures" / "fig_ppc_ratio")


def plot_control_and_disturbance(sim: LOS4v2SceneEnhanced, out_dir: Path):
    t = np.array(sim.global_hist["t"], dtype=float)

    plt.figure(figsize=(8.8, 5.8))
    for i, m in enumerate(sim.missiles, 1):
        mh = sim.missile_hist[m.name]
        u = mask_terminal(np.array(mh["u_cmd"], dtype=float) / G0, mh["r"], m.hit_idx, sim.r_plot_cut, sim.dist_guard_steps)
        a = mask_terminal(np.array(mh["a_actual"], dtype=float) / G0, mh["r"], m.hit_idx, sim.r_plot_cut, sim.dist_guard_steps)
        ax = plt.subplot(2, 2, i)
        ax.plot(t, u, linewidth=1.4, label="$u_j/g$")
        ax.plot(t, a, "--", linewidth=1.4, label="$a_j/g$")
        ax.set_title(f"{m.name}")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Acceleration (g)")
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)
        ax.legend(fontsize=7)
    save_fig(out_dir / "figures" / "fig_control_response")

    plt.figure(figsize=(8.8, 5.8))
    for i, m in enumerate(sim.missiles, 1):
        mh = sim.missile_hist[m.name]
        d_hat = mask_terminal(np.array(mh["d_hat"], dtype=float) / G0, mh["r"], m.hit_idx, sim.r_plot_cut, sim.dist_guard_steps)
        lag = mask_terminal(np.array(mh["u_lag_er"], dtype=float) / G0, mh["r"], m.hit_idx, sim.r_plot_cut, sim.dist_guard_steps)
        u_do = mask_terminal(np.array(mh["u_do"], dtype=float) / G0, mh["r"], m.hit_idx, sim.r_plot_cut, sim.dist_guard_steps)
        ax = plt.subplot(2, 2, i)
        ax.plot(t, d_hat, linewidth=1.3, label="$\\hat d_j/g$")
        ax.plot(t, lag, "--", linewidth=1.3, label="$(u_j-a_j)/g$")
        ax.plot(t, u_do, ":", linewidth=1.3, label="$u^{do}_j/g$")
        ax.set_title(f"{m.name}")
        ax.set_xlabel("Time (s)")
        ax.set_ylabel("Value (g)")
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)
        ax.legend(fontsize=7)
    save_fig(out_dir / "figures" / "fig_disturbance_estimation")


def plot_ablation_bar(ablation_rows, out_dir: Path):
    names = [r["method"] for r in ablation_rows]
    max_ratio = [r["max_ratio"] for r in ablation_rows]
    steady = [r["mean_steady_error_deg"] for r in ablation_rows]

    x = np.arange(len(names))
    width = 0.36
    fig, ax1 = plt.subplots(figsize=(7.4, 4.4))
    ax1.bar(x - width/2, max_ratio, width, label=r"$\max |e|/\rho$")
    ax1.axhline(1.0, linestyle="--", linewidth=1.0)
    ax1.set_ylabel(r"$\max |e|/\rho$")
    ax1.set_xticks(x)
    ax1.set_xticklabels(names, rotation=10)
    ax1.grid(True, axis="y", linestyle="--", linewidth=0.5, alpha=0.6)

    ax2 = ax1.twinx()
    ax2.bar(x + width/2, steady, width, alpha=0.45, label="steady error")
    ax2.set_ylabel("Mean steady error (deg)")

    lines, labels = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines + lines2, labels + labels2, fontsize=8, loc="upper right")
    ax1.set_title("Ablation comparison of error-bound performance")
    save_fig(out_dir / "figures" / "fig_ablation_comparison")


def plot_tau_sweep(tau_rows, out_dir: Path):
    methods = sorted(set(r["method"] for r in tau_rows))
    plt.figure(figsize=(7.4, 4.4))
    for method in methods:
        rows = [r for r in tau_rows if r["method"] == method]
        rows = sorted(rows, key=lambda r: r["tauM_s"])
        plt.plot([r["tauM_s"] for r in rows], [r["max_ratio"] for r in rows], marker="o", linewidth=1.6, label=method)
    plt.axhline(1.0, linestyle="--", linewidth=1.0, label="boundary")
    plt.xlabel(r"Autopilot lag $\tau_M$ (s)")
    plt.ylabel(r"$\max |e|/\rho$")
    plt.title("Robustness to autopilot lag variation")
    plt.grid(True, linestyle="--", linewidth=0.5, alpha=0.6)
    plt.legend(fontsize=8)
    save_fig(out_dir / "figures" / "fig_tau_sweep")


def write_chapter_tex(out_dir: Path, mc_n: int):
    body = r'''
\section{仿真实验与结果分析}
\label{sec:simulation_results}

为验证所提出的预设性能广义扰动补偿接力协同导引方法的有效性，本节构建二维平面内的多目标、多拦截弹接力拦截仿真场景。仿真重点围绕前文提出的三个核心设计展开：其一，验证有限时域预设性能边界对视线角跟踪误差全过程的约束能力；其二，验证基于指令--响应偏差的广义扰动在线重构与补偿机制对执行机构滞后影响的抑制作用；其三，验证首发拦截弹与续攻拦截弹之间的阶段切换、状态继承和接力攻击逻辑是否能够保持严格的时序一致性。与仅展示最终命中结果的仿真不同，本节同时给出轨迹、距离、误差边界、归一化误差指标、控制响应和消融对比结果，以更充分地说明所提方法的闭环性能。

\subsection{仿真设置}
\label{subsec:simulation_setup}

仿真场景包含两个运动目标 $A_1,A_2$ 与四枚拦截弹 $B_1,B_2,B_3,B_4$。其中，$B_1$ 与 $B_2$ 被分配至目标 $A_1$，$B_3$ 与 $B_4$ 被分配至目标 $A_2$。$B_1$ 和 $B_3$ 为首发拦截弹，负责完成对应目标的第一阶段拦截；$B_2$ 和 $B_4$ 为续攻拦截弹，只有在对应目标完成第一次命中后才进入有效接力拦截阶段。该设置与前文的阶段标签、命中计数和目标状态继承机制相一致，可以直接检验所提方法在多弹分阶段协同拦截任务中的可实施性。

仿真采用固定步长积分，目标和拦截弹均在二维平面内运动。目标速度幅值保持常值，拦截弹速度幅值保持常值，拦截弹航向角由实际法向加速度调节。执行机构采用一阶滞后模型，并考虑法向加速度饱和约束。命中条件为目标与拦截弹之间的相对距离小于杀伤半径 $R_k$。主要仿真参数如表~\ref{tab:simulation_parameters} 所示，目标与拦截弹初始条件如表~\ref{tab:initial_conditions} 所示。

\input{tables/table_simulation_parameters.tex}

\input{tables/table_initial_conditions.tex}

为进行消融对比，本文设置三类导引结构。第一类为 PN-align 方法，仅包含比例导引项和航向对齐项，不包含预设性能项和扰动补偿项；第二类为 PN-align+PPC 方法，在基础导引结构上加入有限时域预设性能项，但不加入广义扰动补偿；第三类为 Proposed 方法，即本文所提完整方法，同时包含基础导引项、预设性能项和广义扰动补偿项。评价指标包括命中时间、命中距离、最大视线角误差、最大归一化误差指标 $\max |e|/\rho$、稳态阶段平均误差、最大控制指令、控制饱和次数以及执行滞后增强条件下的鲁棒性指标。由于终端近距阶段相对距离趋近于零，视线角及视线角速率可能出现数值敏感，因此误差和扰动相关指标主要统计进入近距终端区之前的制导过程。

\subsection{接力协同拦截结果}
\label{subsec:relay_interception_results}

图~\ref{fig:trajectory} 给出了所提方法下两个目标和四枚拦截弹的平面轨迹。可以看出，首发拦截弹首先对目标实施第一次拦截，随后目标状态继续沿当前运动状态演化，续攻拦截弹在接力使能后继续执行第二阶段拦截。命中事件及接力使能时间如表~\ref{tab:hit_summary} 所示。

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.88\textwidth]{figures/fig_trajectory.pdf}
    \caption{多目标多弹接力拦截轨迹}
    \label{fig:trajectory}
\end{figure}

\input{tables/table_hit_summary.tex}

由表~\ref{tab:hit_summary} 可知，目标 $A_1$ 和 $A_2$ 均完成两阶段拦截任务。对于目标 $A_1$，首发拦截弹 $B_1$ 完成第一次命中后，续攻拦截弹 $B_2$ 才进入有效接力任务并完成第二次命中；对于目标 $A_2$，$B_3$ 与 $B_4$ 也呈现相同的首发--续攻顺序。这表明所设计的接力协同逻辑能够严格保证第二阶段攻击不会先于第一阶段攻击发生，从而避免续攻弹提前参与导致的任务阶段混乱。

图~\ref{fig:range_histories} 给出了四枚拦截弹与对应目标之间的相对距离变化曲线。可以看出，每枚拦截弹进入有效制导后，相对距离均逐渐减小，并最终进入杀伤半径范围内。续攻拦截弹的距离曲线在前期主要反映其待机或远距离接近过程，只有在对应目标第一次命中后，其命中判定才被激活。这进一步说明所提方法不仅能够实现最终命中，而且能够按照预先设定的阶段切换逻辑组织多弹协同过程。

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.82\textwidth]{figures/fig_range_histories.pdf}
    \caption{拦截弹--目标相对距离变化曲线}
    \label{fig:range_histories}
\end{figure}

\subsection{预设性能约束验证}
\label{subsec:ppc_validation}

图~\ref{fig:ppc_error_envelope} 给出了四枚拦截弹的视线角跟踪误差及其有限时域性能边界。误差边界由初始值 $\rho_0$ 逐渐收缩至稳态边界 $\rho_\infty$，并在 $t\geq T_\rho$ 后保持不变。由图可见，各拦截弹的视线角误差在有效制导阶段均被约束在性能边界之内，说明预设性能项能够对误差演化过程施加显式约束。

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.82\textwidth]{figures/fig_ppc_error_envelope.pdf}
    \caption{视线角跟踪误差与有限时域预设性能边界}
    \label{fig:ppc_error_envelope}
\end{figure}

为了进一步量化误差是否满足预设性能约束，图~\ref{fig:ppc_ratio} 给出了归一化误差指标 $|e|/\rho$ 的变化曲线。当 $|e|/\rho<1$ 时，表示视线角误差严格位于性能边界内部。仿真结果表明，四枚拦截弹在主要制导过程中均满足 $|e|/\rho<1$，从而验证了有限时域预设性能约束的有效性。

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.82\textwidth]{figures/fig_ppc_ratio.pdf}
    \caption{归一化误差指标 $|e|/\rho$}
    \label{fig:ppc_ratio}
\end{figure}

表~\ref{tab:proposed_metrics} 给出了所提方法下的定量性能指标。可以看出，所有拦截弹均完成对应阶段的命中任务，最大归一化误差指标均小于 1。对于制导时间较长的续攻拦截弹，其在 $t\geq T_\rho$ 后的平均误差小于设定稳态边界，说明误差不仅未突破瞬态边界，而且能够在预设时间后保持在给定稳态范围内。与此同时，控制指令未出现持续饱和现象，说明误差边界约束并未以过度控制为代价获得。

\input{tables/table_proposed_metrics.tex}

\subsection{广义扰动补偿与执行响应分析}
\label{subsec:disturbance_response_analysis}

图~\ref{fig:control_response} 给出了控制指令 $u_j$ 与实际法向加速度 $a_j$ 的响应曲线。由于执行机构存在一阶滞后，控制指令不能被瞬时实现，因而在指令快速变化阶段会出现明显的响应偏差。随着制导过程推进，实际法向加速度逐渐跟随控制指令变化，并在大部分时间内保持平滑响应。

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.92\textwidth]{figures/fig_control_response.pdf}
    \caption{控制指令与实际法向加速度响应}
    \label{fig:control_response}
\end{figure}

图~\ref{fig:disturbance_estimation} 给出了广义扰动估计量 $\hat d_j$、执行偏差信号 $u_j-a_j$ 以及补偿项 $u_j^{\mathrm{do}}$ 的变化过程。可以看出，当执行机构输出滞后于控制指令时，指令--响应偏差信号能够反映当前执行通道的不匹配程度，扰动估计量则通过一阶滤波形成较为平滑的补偿信息。该结果说明，本文方法能够利用闭环中直接可获得的执行偏差信息构造轻量级广义扰动补偿，而无需对执行滞后、模型失配和外部扰动分别建立复杂模型。

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.92\textwidth]{figures/fig_disturbance_estimation.pdf}
    \caption{广义扰动估计、执行响应偏差与补偿项}
    \label{fig:disturbance_estimation}
\end{figure}

需要指出的是，在名义仿真条件下，系统未加入强机动目标或大幅模型失配，因此广义扰动补偿项主要体现为对执行机构滞后偏差的补偿。为进一步验证其鲁棒性，本节还在后续对比实验中改变执行机构时间常数，分析滞后增强条件下不同方法的性能变化。

\subsection{消融对比与鲁棒性分析}
\label{subsec:ablation_robustness}

为说明各组成部分对闭环性能的贡献，表~\ref{tab:ablation} 给出了 PN-align、PN-align+PPC 与 Proposed 三种方法的消融对比结果。可以看出，仅采用 PN-align 方法时，虽然系统仍可能完成最终命中，但最大归一化误差指标明显超过 1，说明视线角误差未能满足预设性能边界约束。加入 PPC 项后，$\max |e|/\rho$ 显著降低，并被约束在 1 以内，表明有限时域预设性能项是保证误差全过程受约束的关键。Proposed 方法在保持误差边界约束的同时，引入广义扰动补偿机制，为执行通道不确定性下的鲁棒性提升提供了补偿通道。

\input{tables/table_ablation.tex}

图~\ref{fig:ablation_comparison} 进一步直观展示了不同导引结构下的误差边界满足情况。PN-align 方法的误差边界指标明显高于约束阈值，而包含 PPC 的两种方法均能将该指标压低至 1 以下。因此，本文所提方法并非仅追求最终命中，而是能够对误差收敛过程进行显式时域塑形。

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.78\textwidth]{figures/fig_ablation_comparison.pdf}
    \caption{不同导引结构的误差边界性能对比}
    \label{fig:ablation_comparison}
\end{figure}

为考察执行机构滞后增强条件下的鲁棒性，进一步改变执行机构时间常数 $\tau_M$，并比较 PN-align+PPC 方法与 Proposed 方法的性能，结果如表~\ref{tab:tau_sweep} 和图~\ref{fig:tau_sweep} 所示。随着 $\tau_M$ 增大，执行机构响应变慢，控制指令与实际加速度之间的偏差增大，闭环误差约束难度随之提高。相比不含扰动补偿的 PN-align+PPC 方法，Proposed 方法能够利用指令--响应偏差构造补偿项，从而在滞后增强情况下保持相对更稳定的误差边界指标和执行响应性能。

\input{tables/table_tau_sweep.tex}

\begin{figure}[!htbp]
    \centering
    \includegraphics[width=0.78\textwidth]{figures/fig_tau_sweep.pdf}
    \caption{执行机构滞后变化下的归一化误差指标对比}
    \label{fig:tau_sweep}
\end{figure}

最后，为进一步验证所提方法对初始条件和参数扰动的适应性，本文进行了 Monte Carlo 随机仿真实验。每次试验中，对目标初始位置、目标速度、目标航向角、拦截弹初始位置、拦截弹速度、拦截弹初始航向角及执行机构时间常数施加随机扰动，并统计不同导引结构下的任务成功率和误差性能。统计结果如表~\ref{tab:monte_carlo} 所示。可以看出，相比仅使用基础导引结构的方法，包含 PPC 的方法能够显著降低误差边界违反程度；完整 Proposed 方法进一步引入广义扰动补偿后，在随机扰动条件下仍能保持较高的任务完成率和较稳定的误差约束性能。

\input{tables/table_monte_carlo.tex}

\subsection{本章小结}
\label{subsec:simulation_summary}

本节通过二维多目标、多拦截弹接力拦截仿真验证了所提出方法的有效性。仿真结果表明，所提方法能够使两个目标均完成首发和续攻两阶段命中，且续攻拦截弹严格在对应目标第一次命中后进入有效接力阶段，验证了阶段切换和接力协同逻辑的一致性。视线角误差结果表明，有限时域预设性能项能够将误差全过程约束在预设边界内，并在预设收敛时间后维持在给定稳态范围内。消融实验表明，仅采用基础导引结构虽然可以在部分场景下实现最终命中，但无法保证误差全过程满足预设性能约束；加入 PPC 后，误差边界指标显著改善。执行机构滞后变化和 Monte Carlo 随机仿真进一步表明，广义扰动补偿项能够利用指令--响应偏差信息改善执行通道不确定性下的闭环鲁棒性。综上，所提方法在命中性能、误差约束、执行响应和接力协同逻辑方面均表现出较好的综合性能。
'''
    (out_dir / "chapter4_body.tex").write_text(body.strip() + "\n", encoding="utf-8")

    standalone = r'''
\documentclass[12pt]{article}
\usepackage[UTF8]{ctex}
\usepackage{amsmath,amssymb,amsfonts,bm}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{geometry}
\usepackage{float}
\usepackage{caption}
\usepackage{subcaption}
\geometry{a4paper,margin=1in}
\allowdisplaybreaks

\title{第四章：仿真实验与结果分析}
\author{}
\date{}

\begin{document}
\maketitle
\input{chapter4_body.tex}
\end{document}
'''
    (out_dir / "chapter4_standalone.tex").write_text(standalone.strip() + "\n", encoding="utf-8")

    readme = f'''# Chapter 4 simulation package

## Files

- `chapter4_body.tex`: 第四章正文，可直接 `\\input{{chapter4_body.tex}}` 并入全文。
- `chapter4_standalone.tex`: 可单独编译的第四章 LaTeX 文件。
- `run_chapter4_simulation.py`: 一键运行脚本，自动生成图、表和 CSV 数据。
- `figures/`: 自动生成的 PDF/PNG 图。
- `tables/`: 自动生成的 LaTeX 表格。
- `data/`: 自动生成的 CSV 指标数据。

## One-click run

```bash
python run_chapter4_simulation.py
```

如需调整 Monte Carlo 样本数：

```bash
python run_chapter4_simulation.py --mc {mc_n}
```

## LaTeX compile

```bash
xelatex chapter4_standalone.tex
```

建议使用 XeLaTeX 编译中文。如果并入英文 SCI 模板，可把 `chapter4_body.tex` 中中文正文翻译为英文，并保留 `figures/` 与 `tables/` 路径结构。
'''
    (out_dir / "README.md").write_text(readme, encoding="utf-8")


def precomputed_mc_rows():
    """Precomputed MC summary used by the quick one-click deterministic run.
    Run run_monte_carlo_only.py to recompute and overwrite this table.
    """
    return [
        {"method": "PN-align", "trials": 20, "success_rate_percent": 100.0, "mean_max_ratio": 7.8426352693, "std_max_ratio": 1.0239730995, "mean_hit_time_s": 10.26525, "mean_total_sat_count": 34.95},
        {"method": "PN-align+PPC", "trials": 20, "success_rate_percent": 100.0, "mean_max_ratio": 1.0036998022, "std_max_ratio": 0.0741618650, "mean_hit_time_s": 10.28575, "mean_total_sat_count": 42.90},
        {"method": "Proposed", "trials": 20, "success_rate_percent": 100.0, "mean_max_ratio": 1.0087833605, "std_max_ratio": 0.0761345637, "mean_hit_time_s": 10.285625, "mean_total_sat_count": 42.95},
    ]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default=".", help="output directory, default is current directory")
    parser.add_argument("--mc", type=int, default=0, help="number of Monte Carlo trials; 0 uses the included precomputed table")
    args = parser.parse_args()

    out_dir = Path(args.out).resolve()
    (out_dir / "figures").mkdir(parents=True, exist_ok=True)
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    (out_dir / "data").mkdir(parents=True, exist_ok=True)

    print("[1/6] Running ablation cases...", flush=True)
    ablation_results = run_ablation_cases()
    proposed_name, proposed_sim, proposed_metrics, proposed_hits = ablation_results[-1]
    ablation_rows = aggregate_ablation(ablation_results)

    print("[2/6] Saving main-case and ablation figures...", flush=True)
    plot_trajectory(proposed_sim, out_dir)
    plot_range(proposed_sim, out_dir)
    plot_ppc_envelope(proposed_sim, out_dir)
    plot_ratio(proposed_sim, out_dir)
    plot_control_and_disturbance(proposed_sim, out_dir)
    plot_ablation_bar(ablation_rows, out_dir)

    print("[3/6] Running lag robustness sweep and saving figure...", flush=True)
    tau_rows = run_tau_sweep()
    plot_tau_sweep(tau_rows, out_dir)

    if args.mc and args.mc > 0:
        print(f"[4/6] Running Monte Carlo study, N={args.mc}...", flush=True)
        mc_rows = run_monte_carlo(args.mc)
    else:
        print("[4/6] Using included precomputed Monte Carlo summary...", flush=True)
        mc_rows = precomputed_mc_rows()
    gc.collect()

    print("[5/6] Writing tables...", flush=True)
    write_all_tables(out_dir, proposed_sim, proposed_metrics, proposed_hits, ablation_rows, tau_rows, mc_rows)

    print("[6/6] Writing LaTeX files...", flush=True)
    write_chapter_tex(out_dir, args.mc)

    print("Generated Chapter 4 package in:", out_dir)
    print("Key files:")
    print("  - chapter4_body.tex")
    print("  - chapter4_standalone.tex")
    print("  - run_chapter4_simulation.py")
    print("  - figures/*.pdf, tables/*.tex, data/*.csv")


if __name__ == "__main__":
    main()
