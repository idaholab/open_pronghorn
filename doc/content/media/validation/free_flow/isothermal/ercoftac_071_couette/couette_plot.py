"""Compare the reference solutions for ERCOFTAC 071 with the DNS data."""

import os

import matplotlib.pyplot as plt
import numpy as np

# To make the relative paths work
os.chdir(os.path.dirname(os.path.realpath(__file__)))

validation_folder = (
    "../../../../../../../validation/free_flow/isothermal/ercoftac_071_couette/"
)

# Maximum velocity error allowed by the validation test, normalized by the plate speed
max_error = 0.02

############################ Model variants #############################
# "file" is the reference profile in gold/, "label" is the legend text
k_eps_variants = [
    {
        "file": "couette_csv_profile_FINAL.csv",
        "label": r"two-layer k-$\varepsilon$, Wolfstein",
    },
    {
        "file": "couette_norris_reynolds_profile_FINAL.csv",
        "label": r"two-layer k-$\varepsilon$, Norris-Reynolds",
    },
]

############################ Plot settings #############################

# Formal appearance
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 12,
        "axes.labelcolor": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "axes.titlesize": 14,
        "axes.titleweight": "bold",
    }
)

############################ Read .csv Data ############################

d, u_dns = np.loadtxt(
    validation_folder + "umean.csv", delimiter=",", skiprows=1, unpack=True
)

# The flow is antisymmetric, so we show the lower half of the gap with the
# velocity relative to the lower plate, which is the DNS convention.
profiles = []
for m in k_eps_variants:
    data = np.genfromtxt(
        validation_folder + "gold/" + m["file"], delimiter=",", names=True
    )
    y = np.r_[0.0, data["y"]]
    u = np.r_[0.0, 1.0 + data["vel_x"]]
    profiles.append((y, u))

############################ Velocity Profile ############################

fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(7, 7), sharex=True, gridspec_kw={"height_ratios": [3, 2]}
)

ax1.plot(d, u_dns, "k.", markersize=8, label="DNS, Bech et al. (1995)")
for m, (y, u) in zip(k_eps_variants, profiles):
    ax1.plot(y, u, label=f"OpenPronghorn {m['label']}")

ax1.set_ylabel(r"$\mathrm{U/U_w}$", fontsize=14)
ax1.set_xlim([0, 1])
ax1.set_ylim([0, 1.05])
ax1.grid(True)
ax1.legend(loc="lower right", fontsize=10)
ax1.set_title("Mean Velocity Relative to the Lower Plate")

############################ Difference to the DNS ############################

ax2.axhline(max_error, color="r", linestyle=":", label="Maximum error allowed")
ax2.axhline(-max_error, color="r", linestyle=":")
for m, (y, u) in zip(k_eps_variants, profiles):
    ax2.plot(
        d,
        np.interp(d, y, u) - u_dns,
        linestyle="--",
        marker="o",
        markersize=3,
    )

ax2.set_xlabel(r"$\mathrm{y/h}$", fontsize=14)
ax2.set_ylabel(r"$\mathrm{(U - U_{DNS})/U_w}$", fontsize=14)
ax2.set_ylim([-1.5 * max_error, 1.5 * max_error])
ax2.grid(True)
ax2.legend(loc="lower right", fontsize=10)
ax2.set_title("Difference to the DNS")

fig.tight_layout()
fig.savefig("couette_profile.png", dpi=300, bbox_inches="tight")
