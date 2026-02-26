from __future__ import annotations

import argparse
import json
from pathlib import Path

from amr_predictai.data_collection.genomeindia_downloader import (
    GenomeIndiaConfig,
    GenomeIndiaDownloader,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Collect GenomeIndia data using a configurable login + download flow."
    )
    parser.add_argument(
        "--config",
        required=True,
        help="Path to GenomeIndia downloader config JSON.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    cfg_path = Path(args.config)
    if not cfg_path.exists():
        raise SystemExit(f"Config not found: {cfg_path}")
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    config = GenomeIndiaConfig.from_dict(cfg)
    downloader = GenomeIndiaDownloader(config)
    report = downloader.run()
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
