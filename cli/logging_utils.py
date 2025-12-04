from __future__ import annotations

import logging
import sys
from pathlib import Path
from typing import Optional

try:
    from rich.logging import RichHandler
except Exception:  # pragma: no cover - fallback for minimal environments
    RichHandler = None  # type: ignore


def configure_logging(verbose: bool = False, log_file: Optional[Path] = None) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    handlers = []
    if RichHandler is not None:
        handlers.append(RichHandler(rich_tracebacks=True, markup=True))
    else:  # pragma: no cover
        handler = logging.StreamHandler(sys.stderr)
        handlers.append(handler)

    if log_file:
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_formatter = logging.Formatter(
            "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
        )
        file_handler.setFormatter(file_formatter)
        handlers.append(file_handler)

    logging.basicConfig(
        level=level,
        format="%(message)s",
        handlers=handlers,
        force=True,  # Ensure we override any existing config
    )


def get_logger(name: Optional[str] = None) -> logging.Logger:
    return logging.getLogger(name or __name__)
