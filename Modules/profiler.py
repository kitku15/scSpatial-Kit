import os
import glob
import argparse
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt
import seaborn as sns


def clean_rule_name(rule_series):
    """Strips the _run_hash suffix from rule names."""
    return rule_series.str.replace(r"(_run_[a-f0-9]+)?$", "", regex=True)


def summarize_run(benchmark_dir, output_dir):
    """Generates a profiling report specific to the current analysis run."""
    benchmarks = glob.glob(f"{benchmark_dir}/*.txt")
    if not benchmarks:
        print("No benchmark files found. Skipping report generation.")
        return

    all_data = []
    for b in benchmarks:
        try:
            df = pd.read_csv(b, sep="\t")
            if df.empty:
                continue
            df["rule_raw"] = Path(b).stem
            all_data.append(df)
        except Exception as e:
            print(f"Warning: Could not parse {b}: {e}")

    if not all_data:
        return

    df = pd.concat(all_data, ignore_index=True)
    df["rule"] = clean_rule_name(df["rule_raw"])

    # Aggregate in case a rule ran multiple times (e.g., parameter sweep)
    summary = (
        df.groupby("rule")
        .agg(
            max_rss_mb=("max_rss", "max"),
            wall_time_min=("s", lambda x: x.max() / 60.0),
            cpu_time_min=("cpu_time", lambda x: x.max() / 60.0),
            mean_load=("mean_load", "mean"),
        )
        .reset_index()
    )

    os.makedirs(output_dir, exist_ok=True)

    # 1. Plotting Actual Resource Usage
    plt.style.use("ggplot")
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Sort for better visualization
    summary_mem = summary.sort_values(by="max_rss_mb", ascending=False)
    sns.barplot(
        data=summary_mem, x="max_rss_mb", y="rule", ax=axes[0], color="steelblue"
    )
    axes[0].set_title("Peak Memory Usage by Module")
    axes[0].set_xlabel("Max RSS (MB)")
    axes[0].set_ylabel("")

    summary_time = summary.sort_values(by="wall_time_min", ascending=False)
    sns.barplot(
        data=summary_time, x="wall_time_min", y="rule", ax=axes[1], color="darkorange"
    )
    axes[1].set_title("Execution Time by Module")
    axes[1].set_xlabel("Wall Time (Minutes)")
    axes[1].set_ylabel("")

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "run_profiling_summary.png"), dpi=300)
    plt.close()

    # 2. Markdown Report
    md_content = "# Analysis Run: Resource Profiling Report\n\n"
    md_content += "This report summarizes the exact computational resources consumed by each module in this specific analysis run.\n\n"

    md_content += "| Module | Peak RAM (MB) | Wall Time (Min) | CPU Time (Min) | Mean CPU Load (%) |\n"
    md_content += "|--------|---------------|-----------------|----------------|-------------------|\n"

    # Sort alphabetically for the table
    summary_table = summary.sort_values(by="rule")
    for _, row in summary_table.iterrows():
        md_content += f"| `{row['rule']}` | {row['max_rss_mb']:.1f} | {row['wall_time_min']:.2f} | {row['cpu_time_min']:.2f} | {row['mean_load']:.1f} |\n"

    with open(os.path.join(output_dir, "profiling_report.md"), "w") as f:
        f.write(md_content)

    # Optionally save raw aggregated data for your records
    summary.to_csv(os.path.join(output_dir, "aggregated_metrics.csv"), index=False)
    print(f"Profiler: Analysis-specific report generated in {output_dir}/")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="HPC Profiling Engine - Analysis Specific"
    )
    parser.add_argument("command", choices=["summarize"], help="Command to run")
    parser.add_argument(
        "--benchmarks", required=True, help="Path to benchmark directory"
    )
    parser.add_argument("--outdir", required=True, help="Output directory for reports")

    args = parser.parse_args()

    if args.command == "summarize":
        summarize_run(args.benchmarks, args.outdir)
