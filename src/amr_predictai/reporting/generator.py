from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path


def _fmt_pct(value: float) -> str:
    return f"{value * 100:.1f}%"


def prediction_to_text_report(prediction: dict) -> str:
    pathogen = prediction["pathogen"]["label"]
    pathogen_conf = _fmt_pct(prediction["pathogen"]["confidence"])
    antibiotic_lines = []
    for ab, details in sorted(prediction["antibiotic_predictions"].items()):
        status = details["label"]
        conf = _fmt_pct(details["confidence"])
        antibiotic_lines.append(f"- {ab}: {status} ({conf})")

    recommended = prediction.get("recommended_sensitive_antibiotics", [])
    if recommended:
        rec_text = ", ".join(recommended)
    else:
        rec_text = "No sensitive antibiotic predicted"

    ts = datetime.now(timezone.utc).isoformat()
    return (
        "========================================\n"
        "AMR-PredictAI India - Prediction Report\n"
        "========================================\n"
        f"Generated (UTC): {ts}\n"
        f"Input file: {prediction.get('input_file', 'N/A')}\n\n"
        f"Pathogen: {pathogen}\n"
        f"Confidence: {pathogen_conf}\n\n"
        "Antibiotic Resistance Profile:\n"
        + "\n".join(antibiotic_lines)
        + "\n\n"
        f"Recommended sensitive options: {rec_text}\n\n"
        "Research-use only. Not for standalone clinical diagnosis.\n"
    )


def save_json(data: dict, path: str | Path) -> Path:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return out


def save_text_report(report: str, path: str | Path) -> Path:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(report, encoding="utf-8")
    return out


class ReportGenerator:
    """
    Backward-compatible wrapper for UI modules.
    """

    @staticmethod
    def to_text(prediction: dict) -> str:
        return prediction_to_text_report(prediction)

    @staticmethod
    def save_json(prediction: dict, path: str | Path) -> Path:
        return save_json(prediction, path)

    @staticmethod
    def save_text(prediction: dict, path: str | Path) -> Path:
        report = prediction_to_text_report(prediction)
        return save_text_report(report, path)
