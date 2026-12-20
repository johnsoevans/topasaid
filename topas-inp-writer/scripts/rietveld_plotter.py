#!/usr/bin/env python
"""Former name of topasaid_plotter.py (TopasAId 1.x), kept for one release so old commands and
shortcuts still work: runs topasaid_plotter.py with the same arguments."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from topasaid_plotter import main  # noqa: E402

if __name__ == "__main__":
    main()
