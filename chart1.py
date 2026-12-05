import re
import numpy as np
import matplotlib.pyplot as plt


INPUT_FILE = "speedups.txt"
OUTPUT_FILE = "single_thread_speedups.png"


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

            # Extract rows containing thread measurements
            if current_operation is None:
                continue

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

# L and N configurations
configurations = [
    (8, 13),
    (8, 14),
    (8, 15),
    (12, 13),
    (12, 14),
    (12, 15),
    (16, 13),
    (16, 14),
    (16, 15)
]

# --------------------------------------------------
# Plot
# --------------------------------------------------

fig, ax = plt.subplots(figsize=(16, 6))

x = np.arange(len(operations))

number_of_bars = len(configurations)
bar_width = 0.085

offsets = (
    np.arange(number_of_bars)
    - (number_of_bars - 1) / 2
) * bar_width

for i, (L, N) in enumerate(configurations):

    values = [
        data[operation][1][i]
        for operation in operations
    ]

    ax.bar(
        x + offsets[i],
        values,
        width=bar_width,
        label=rf"$L={L}, N=2^{{{N}}}$"
    )

# --------------------------------------------------
# Formatting
# --------------------------------------------------

ax.set_xlabel("Operations", fontsize=15)
ax.set_ylabel("Speedup", fontsize=15)
ax.set_ylim(0.9, 2.5)

# ax.set_title(
#     "Single-thread Speedup of Optimized CKKS Operations",
#     fontsize=15
# )

ax.set_xticks(x)
ax.set_xticklabels(operations, rotation=30, ha="right")

ax.tick_params(axis='x', labelsize=13)
ax.tick_params(axis='y', labelsize=13)

ax.grid(axis="y", linestyle="--", alpha=0.4)

ax.legend(
    title="Parameters",
    ncol=1,
    fontsize=13,
    title_fontsize=13,
    loc="upper left",
    bbox_to_anchor=(1.01, 1)
)

plt.tight_layout()

plt.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
plt.show()
