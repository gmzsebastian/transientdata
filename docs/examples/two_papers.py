"""Combine the photometry of two papers into one light curve."""

from transientdata import process_paper

# Settings
TARGET = "SN2023ixf"
BIBCODES = ["2023ApJ...955L...8H", "2023ApJ...953L..16H"]
OUTPUT_DIR = "."

for bibcode in BIBCODES:
    final_table = process_paper(bibcode, target=TARGET, output_dir=OUTPUT_DIR)

print(f"The light curve is in {final_table}")
