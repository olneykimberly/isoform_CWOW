#!/usr/bin/env python3
"""GENCODE transcripts as BED12 for minimap2 --junc-bed: calls gtf_to_bed12() of
scripts/08_isoquant_discovery/01_PrepareInputs.py, so the BED is identical to the one step 08 writes.
Usage: junction_bed.py <gencode.gtf> <out.bed12>
"""
import importlib.util
import logging
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "scripts" / "07_reference_curation"))   # curation_lib, imported by 01_PrepareInputs
spec = importlib.util.spec_from_file_location("prepare_inputs", root / "scripts/08_isoquant_discovery/01_PrepareInputs.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
mod.gtf_to_bed12(sys.argv[1], sys.argv[2], logging.getLogger("junction_bed"))
