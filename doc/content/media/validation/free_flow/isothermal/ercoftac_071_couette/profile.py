"""Compare the reference solution for ERCOFTAC 071 with the DNS data."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

here = Path(__file__).resolve().parent
case = here.parents[6] / "validation/free_flow/isothermal/ercoftac_071_couette"
profile = np.genfromtxt(
    case / "gold/couette_csv_profile_FINAL.csv", delimiter=",", names=True
)
d, dns = np.loadtxt(case / "umean.csv", delimiter=",", skiprows=1, unpack=True)
y = np.r_[0, profile["y"]]
u = np.r_[0, 1 + profile["vel_x"]]

fig, (ax, residual) = plt.subplots(
    2, 1, figsize=(7.2, 5), sharex=True, height_ratios=[3, 1], layout="constrained"
)
ax.plot(y, u, color="#006580", lw=2, label=f"OpenPronghorn, {len(profile)} cells")
ax.scatter(
    d,
    dns,
    facecolor="white",
    edgecolor="#b74816",
    s=22,
    zorder=3,
    label="Bech et al. DNS",
)
ax.set(ylabel=r"Wall-relative velocity $U/U_w$", ylim=(0, 1.05))
ax.legend(frameon=False, loc="lower right")
residual.axhline(0, color="0.5", lw=0.8)
residual.plot(d, np.interp(d, y, u) - dns, ".-", color="#006580")
residual.set(
    xlim=(0, 1), xlabel=r"Distance from the lower plate $y/h$", ylabel="Model − DNS"
)
for panel in (ax, residual):
    panel.spines[["top", "right"]].set_visible(False)
    panel.grid(axis="y", alpha=0.2)
fig.savefig(here / "profile.png", dpi=160)
