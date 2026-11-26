"""Reproduce the certified mirror report, statistics and figures."""
from pathlib import Path
import importlib.util

def main():
    source=Path(__file__).resolve().parents[1]/'repair/scripts/refresh_local.py'
    spec=importlib.util.spec_from_file_location('refresh_mirror',source)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    module.main()

if __name__=='__main__':main()
