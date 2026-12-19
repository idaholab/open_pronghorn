"""Mean velocity across the gap for ERCOFTAC 071, used for the landing-page tile."""

import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrow, Rectangle

# To make the relative paths work
os.chdir(os.path.dirname(os.path.realpath(__file__)))

validation_folder = (
    "../../../../../../../validation/free_flow/isothermal/ercoftac_071_couette/"
)

# Reference solution of the Wolfstein variant, with the no-slip values at the plates
data = np.genfromtxt(
    validation_folder + "gold/couette_csv_profile_FINAL.csv", delimiter=",", names=True
)
y = np.r_[0.0, data["y"], 2.0]
u = np.r_[-1.0, data["vel_x"], 1.0]

# Drawing extents in units of h: streamwise length and plate thickness
length = 6.6
plate_thickness = 0.16

# The flow is fully developed, so the field is constant in the streamwise direction
y_fine = np.linspace(0.0, 2.0, 600)
u_fine = np.interp(y_fine, y, u)

fig = plt.figure(figsize=(9.9, 3.3))
ax = fig.add_axes([0, 0, 1, 1])
ax.imshow(
    np.tile(u_fine[:, None], (1, 2)),
    extent=[0, length, 0, 2],
    origin="lower",
    cmap="coolwarm",
    vmin=-1,
    vmax=1,
    aspect="auto",
    interpolation="bilinear",
)

# Plates moving in opposite directions
for y0, direction in ((-plate_thickness, -1), (2.0, 1)):
    ax.add_patch(Rectangle((0, y0), length, plate_thickness, color="#5f5c5a"))
    for x0 in np.arange(0.5, length, 1.1):
        ax.add_patch(
            FancyArrow(
                x0 - 0.18 * direction,
                y0 + 0.5 * plate_thickness,
                0.36 * direction,
                0,
                width=0.025,
                head_width=0.09,
                head_length=0.1,
                length_includes_head=True,
                color="#e8e6e3",
            )
        )

# Velocity glyphs at three stations; the arrow length is proportional to u/U_w
glyph_scale = 0.75
y_glyphs = np.linspace(0.04, 1.96, 25)
for x_station in (1.3, 3.3, 5.3):
    ax.plot([x_station, x_station], [0, 2], color="black", lw=0.8, alpha=0.6)
    ax.plot(x_station + glyph_scale * u_fine, y_fine, color="black", lw=1.4)
    for y_glyph, u_glyph in zip(y_glyphs, np.interp(y_glyphs, y, u)):
        # Skip arrows too short to draw a head near the centerline
        if abs(u_glyph) > 0.04:
            ax.add_patch(
                FancyArrow(
                    x_station,
                    y_glyph,
                    glyph_scale * u_glyph,
                    0,
                    width=0.008,
                    head_width=0.045,
                    head_length=min(0.07, 0.5 * glyph_scale * abs(u_glyph)),
                    length_includes_head=True,
                    color="black",
                    alpha=0.85,
                )
            )

ax.set_xlim(0, length)
ax.set_ylim(-plate_thickness, 2 + plate_thickness)
ax.axis("off")
fig.savefig("couette_icon.png", dpi=160)
