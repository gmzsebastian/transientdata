"""Plot the calibrated light curve of a target. Needs matplotlib."""

import matplotlib.pyplot as plt
from astropy.table import Table

# Settings
TABLE = "SN2023ixf/final_photometry.csv"
FIGURE = "light_curve.png"
REFERENCE_MJD = 60082.75
# Filter: (color, offset in mag)
FILTERS = {
    "U": ("#7b3fa0", -2),
    "B": ("#2b6cb8", -1),
    "g": ("#1b9e77", 0),
    "V": ("#7a9a01", 1),
    "r": ("#d1495b", 2),
    "i": ("#8c4a2f", 3),
}

data = Table.read(TABLE)
data = data[data["included"] == "True"]

fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
for name, (color, offset) in FILTERS.items():
    rows = data[data["Filter"] == name]
    phase = rows["MJD"] - REFERENCE_MJD
    mag = rows["Magnitude"] + offset
    limit = rows["Upper Limit"] == "True"
    label = f"{name} {offset:+d}" if offset else name
    ax.errorbar(
        phase[~limit], mag[~limit], rows["Magnitude Error"][~limit],
        fmt="o", ms=3, lw=0.8, color=color, label=label,
    )
    ax.scatter(phase[limit], mag[limit], marker="v", s=30, facecolor="none", edgecolor=color)

ax.invert_yaxis()
ax.set_xlabel(f"Days since MJD {REFERENCE_MJD}")
ax.set_ylabel("AB magnitude + offset")
ax.legend(ncols=3, frameon=False)
fig.savefig(FIGURE, dpi=110)
print(f"Saved {FIGURE}")
