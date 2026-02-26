from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from amr_predictai.feature_extraction.gene_extractor import CARDGeneExtractor
from amr_predictai.models.predictor import AMRPredictor
from amr_predictai.reporting.generator import prediction_to_text_report


RESISTANCE_LABELS = {"R": "Resistant", "I": "Intermediate", "S": "Sensitive"}


def get_status_color(label: str) -> str:
    if label == "R":
        return "#ffcccc"
    if label == "S":
        return "#ccffcc"
    return "#fff4cc"


@st.cache_resource
def load_predictor(model_path: str) -> AMRPredictor:
    return AMRPredictor(model_path)


def convert_prediction_to_dataframe(prediction: dict) -> pd.DataFrame:
    rows = []
    for antibiotic, details in sorted(prediction["antibiotic_predictions"].items()):
        code = details["label"]
        rows.append(
            {
                "Antibiotic": antibiotic,
                "Prediction": RESISTANCE_LABELS.get(code, code),
                "Code": code,
                "Confidence": f"{details['confidence']:.1%}",
            }
        )
    return pd.DataFrame(rows)


def run_card_extraction_if_needed(
    mode: str,
    uploaded_fasta: Path,
    card_db_fasta: str,
) -> dict[str, int] | None:
    if mode != "comprehensive":
        return None
    if not card_db_fasta:
        return None
    extractor = CARDGeneExtractor(card_db_fasta)
    return extractor.extract_gene_presence(uploaded_fasta)


def main() -> None:
    st.set_page_config(
        page_title="AMR-PredictAI India",
        page_icon="AMR",
        layout="wide",
    )

    st.title("AMR-PredictAI India")
    st.caption("Research-use AMR prediction from bacterial FASTA sequences.")

    with st.sidebar:
        st.header("Model")
        model_file = st.text_input(
            "Model file (.joblib)",
            value=str(ROOT / "models" / "trained" / "amr_model.joblib"),
        )
        st.header("Mode")
        mode = st.radio(
            "Analysis mode",
            options=["quick", "comprehensive"],
            horizontal=True,
        )
        card_db_fasta = st.text_input(
            "CARD DB FASTA path (for comprehensive mode)",
            value="",
            help="Optional. Requires BLAST+ binaries in PATH.",
        )
        st.markdown("---")
        st.caption(
            "Disclaimer: Research/education use only. Not a standalone clinical diagnostic."
        )

    uploaded = st.file_uploader(
        "Upload FASTA file",
        type=["fasta", "fa", "fna", "txt"],
    )
    run = st.button("Analyze Genome", type="primary", disabled=uploaded is None)

    if not run or uploaded is None:
        return

    model_path = Path(model_file)
    if not model_path.exists():
        st.error(f"Model not found: {model_path}")
        return

    with tempfile.TemporaryDirectory() as tmp:
        fasta_path = Path(tmp) / uploaded.name
        fasta_path.write_bytes(uploaded.getvalue())

        predictor = load_predictor(str(model_path))
        card_presence: dict[str, int] | None = None

        if mode == "comprehensive" and predictor.card_gene_columns:
            with st.spinner("Extracting CARD genes with BLAST..."):
                try:
                    card_presence = run_card_extraction_if_needed(mode, fasta_path, card_db_fasta)
                except Exception as exc:
                    st.warning(
                        f"CARD extraction unavailable ({exc}). Falling back to k-mer only values for missing genes."
                    )

        with st.spinner("Running AMR prediction..."):
            prediction = predictor.predict_from_file(
                fasta_file=fasta_path,
                mode=mode,
                card_gene_presence=card_presence,
            )

    st.subheader("Pathogen")
    st.metric(
        "Predicted pathogen",
        prediction["pathogen"]["label"],
        f"{prediction['pathogen']['confidence']:.1%} confidence",
    )

    st.subheader("Antibiotic profile")
    result_df = convert_prediction_to_dataframe(prediction)
    st.dataframe(result_df, hide_index=True, use_container_width=True)

    resistant = int((result_df["Code"] == "R").sum())
    intermediate = int((result_df["Code"] == "I").sum())
    sensitive = int((result_df["Code"] == "S").sum())
    col1, col2, col3 = st.columns(3)
    col1.metric("Resistant", resistant)
    col2.metric("Intermediate", intermediate)
    col3.metric("Sensitive", sensitive)

    recommended = prediction.get("recommended_sensitive_antibiotics", [])
    if recommended:
        st.success(f"Recommended sensitive options: {', '.join(recommended[:5])}")
    else:
        st.warning("No sensitive antibiotics predicted in current panel.")

    json_payload = json.dumps(prediction, indent=2)
    text_report = prediction_to_text_report(prediction)

    down_col1, down_col2 = st.columns(2)
    down_col1.download_button(
        "Download JSON",
        data=json_payload,
        file_name=f"{Path(uploaded.name).stem}_amr_report.json",
        mime="application/json",
        use_container_width=True,
    )
    down_col2.download_button(
        "Download Text Report",
        data=text_report,
        file_name=f"{Path(uploaded.name).stem}_amr_report.txt",
        mime="text/plain",
        use_container_width=True,
    )


if __name__ == "__main__":
    main()
