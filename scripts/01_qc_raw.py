#!/usr/bin/env python3
"""Fase independiente 01_qc_raw de la canalización unificada."""
from stages import stage_cli

if __name__ == "__main__":
    stage_cli("01_qc_raw")