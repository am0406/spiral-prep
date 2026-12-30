#!/usr/bin/env python3
"""Run one of villa's scripts without PyTorch and kornia, which build_track_crossings.py loads but doesn't use for this step.

  python benchmarks/without_torch.py PATH_TO_VILLA/spiral-fitting/build_track_crossings.py ARGUMENTS ...

Two empty modules take their place, so nobody has to install them. villa's side gets faster by this, not slower.
"""
import os, runpy, sys
from unittest.mock import MagicMock
for m in ('torch', 'torch.nn', 'torch.nn.functional', 'torch.utils', 'torch.utils.data', 'kornia', 'kornia.geometry', 'kornia.filters'): sys.modules[m] = MagicMock()
sys.argv = sys.argv[1:]; sys.path[0] = os.path.dirname(os.path.abspath(sys.argv[0])); runpy.run_path(sys.argv[0], run_name='__main__')
