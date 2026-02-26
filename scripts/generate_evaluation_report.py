from __future__ import annotations

import argparse
import json
from datetime import datetime
from pathlib import Path
from statistics import mean
from typing import Any


def _safe_mean(values: list[float]) -> float:
    return float(mean(values)) if values else 0.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate Markdown + JSON evaluation report from pipeline artifacts."
    )
    parser.add_argument(
        "--metrics",
        default="output/real_india_v1/05_models/train_metrics.json",
        help="Path to train_metrics.json",
    )
    parser.add_argument(
        "--evaluation",
        default="output/real_india_v1/06_evaluation/evaluation_report.json",
        help="Path to evaluation_report.json",
    )
    parser.add_argument(
        "--out-dir",
        default="output/real_india_v1/06_evaluation",
        help="Output directory for generated reports.",
    )
    return parser.parse_args()


def _extract_rows(holdout_metrics: dict[str, Any]) -> list[dict[str, Any]]:
    rows = []
    for antibiotic, metrics in holdout_metrics.items():
        accuracy = metrics.get("accuracy")
        f1w = metrics.get("f1_weighted")
        status = "Ready" if isinstance(accuracy, (int, float)) and accuracy >= 0.8 else "Needs improvement"
        rows.append(
            {
                "antibiotic": antibiotic,
                "accuracy": float(accuracy) if isinstance(accuracy, (int, float)) else None,
                "f1_weighted": float(f1w) if isinstance(f1w, (int, float)) else None,
                "n_test": metrics.get("n_test"),
                "status": status,
            }
        )
    rows.sort(key=lambda x: (x["accuracy"] is None, -(x["accuracy"] or -1)))
    return rows


def generate_report(metrics_path: Path, evaluation_path: Path, out_dir: Path) -> dict[str, Any]:
    metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
    evaluation = json.loads(evaluation_path.read_text(encoding="utf-8"))
    holdout_metrics = evaluation.get("holdout_metrics", metrics.get("holdout_metrics", {}))
    rows = _extract_rows(holdout_metrics)

    accuracies = [r["accuracy"] for r in rows if isinstance(r["accuracy"], float)]
    avg_accuracy = _safe_mean(accuracies)
    best = max(rows, key=lambda r: r["accuracy"] or -1) if rows else None
    worst = min(rows, key=lambda r: r["accuracy"] or 999) if rows else None

    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    lines = [
        "# AMR-PredictAI India - Evaluation Report",
        "",
        f"Generated: {timestamp}",
        "",
        "## Evidence Statement",
        "",
        "This report contains measured metrics from pipeline artifacts only.",
        "No unverified clinical or performance claims are included.",
        "",
        "## Executive Summary",
        "",
        "| Metric | Value |",
        "|--------|-------|",
        f"| Total antibiotics evaluated | {len(rows)} |",
        f"| Average holdout accuracy | {avg_accuracy:.1%} |",
        f"| Target accuracy | {evaluation.get('target_accuracy', 'N/A')} |",
        f"| Target met | {evaluation.get('target_met', False)} |",
    ]
    if best:
        lines.append(f"| Best antibiotic | {best['antibiotic']} ({best['accuracy']:.1%}) |")
    if worst:
        lines.append(f"| Lowest antibiotic | {worst['antibiotic']} ({worst['accuracy']:.1%}) |")

    lines.extend(
        [
            "",
            "## Detailed Holdout Results",
            "",
            "| Antibiotic | Accuracy | F1 (weighted) | Test Samples | Status |",
            "|------------|----------|---------------|--------------|--------|",
        ]
    )
    for row in rows:
        acc_text = f"{row['accuracy']:.1%}" if isinstance(row["accuracy"], float) else "N/A"
        f1_text = f"{row['f1_weighted']:.3f}" if isinstance(row["f1_weighted"], float) else "N/A"
        lines.append(
            f"| {row['antibiotic']} | {acc_text} | {f1_text} | {row['n_test']} | {row['status']} |"
        )

    lines.extend(
        [
            "",
            "## Disclaimer",
            "",
            "- Research-use software only.",
            "- External clinical validation and regulatory review are pending.",
            "- Not a standalone diagnostic tool.",
            "",
        ]
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    md_file = out_dir / "EVALUATION_REPORT.md"
    md_file.write_text("\n".join(lines), encoding="utf-8")

    summary = {
        "generated_at": datetime.now().isoformat(),
        "n_antibiotics": len(rows),
        "average_holdout_accuracy": avg_accuracy,
        "target_accuracy": evaluation.get("target_accuracy"),
        "target_met": evaluation.get("target_met"),
        "best_antibiotic": best["antibiotic"] if best else None,
        "best_accuracy": best["accuracy"] if best else None,
        "worst_antibiotic": worst["antibiotic"] if worst else None,
        "worst_accuracy": worst["accuracy"] if worst else None,
        "holdout_rows": rows,
        "antibiotic_status": evaluation.get("antibiotic_status", {}),
        "label_coverage": evaluation.get("label_coverage"),
    }
    summary_file = out_dir / "evaluation_summary.json"
    summary_file.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    args = parse_args()
    summary = generate_report(
        metrics_path=Path(args.metrics),
        evaluation_path=Path(args.evaluation),
        out_dir=Path(args.out_dir),
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
