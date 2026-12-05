import re
import numpy as np
import matplotlib.pyplot as plt


INPUT_FILE = "speedups.txt"
OUTPUT_FILE = "multithread_speedups.png"


def parse_latex_table(filename):
    """Extract operations, thread counts and numerical values."""

    data = {}
    current_operation = None

    with open(filename, "r") as file:
        for line in file:

            # Extract operation name
            match = re.search(r'\\textbf\{([^}]+)\}', line)

            if match:
                operation = match.group(1).strip()

                if operation != "Operations":
                    current_operation = operation
                    data[current_operation] = {}

            if current_operation is None:
                continue

            # Extract thread count
            match = re.search(r'&\s*\$(\d+)\$\s*&', line)

            if not match:
                continue

            threads = int(match.group(1))
            fields = line.split("&")

            values = []

            for field in fields[2:]:
                number = re.search(
                    r'\$([0-9]+(?:\.[0-9]+)?)\$',
                    field
                )

                if number:
                    values.append(float(number.group(1)))

            if len(values) == 9:
                data[current_operation][threads] = values

    return data


# --------------------------------------------------
# Read input
# --------------------------------------------------

data = parse_latex_table(INPUT_FILE)

operations = list(data.keys())

# Column corresponding to L=16 and N=2^15
# Index 6 = L16, N2^13
# Index 7 = L16, N2^14
# Index 8 = L16, N2^15

COLUMN_INDEX = 8

threads = [2, 4, 8]

# --------------------------------------------------
# Calculate relative speedups
# --------------------------------------------------

speedups = {}

for operation in operations:

    baseline = data[operation][1][COLUMN_INDEX]

    speedups[operation] = {}

    for thread in threads:

        multithread_value = data[operation][thread][COLUMN_INDEX]

        speedups[operation][thread] = (
            multithread_value / baseline
        )


# --------------------------------------------------
# Plot
# --------------------------------------------------

fig, ax = plt.subplots(figsize=(14, 6))

x = np.arange(len(operations))

bar_width = 0.23

offsets = [-bar_width, 0, bar_width]

for i, thread in enumerate(threads):

    values = [
        speedups[operation][thread]
        for operation in operations
    ]

    ax.bar(
        x + offsets[i],
        values,
        width=bar_width,
        label=f"{thread} threads"
    )

# Reference line: single-thread performance
# ax.axhline(
#     y=1.0,
#     linestyle="--",
#     linewidth=1.2,
#     label="1-thread reference"
# )

# --------------------------------------------------
# Formatting
# --------------------------------------------------

ax.set_xlabel("Operations", fontsize=15)

ax.set_ylabel(
    "Speedup relative to 1 thread",
    fontsize=15
)

# ax.set_title(
#     r"Multi-thread Scaling ($L=16$, $N=2^{15}$)",
#     fontsize=15
# )

ax.set_xticks(x)
ax.set_xticklabels(operations, rotation=30, ha="right")

ax.tick_params(axis='x', labelsize=13)
ax.tick_params(axis='y', labelsize=13)

ax.grid(axis="y", linestyle="--", alpha=0.4)

ax.legend(fontsize=13)

plt.tight_layout()

plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
plt.show()