"""Prepare this project's two-cell example in a new folder, without running tracking."""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent/"tests"))
from droplet_tracker import api
from test_droplet_results import make_case


def prepare(folder):
    folder.mkdir(parents=True, exist_ok=False)

    def save(name, obj):
        with (folder/name).open("x", encoding="utf-8") as stream:
            json.dump(obj, stream, ensure_ascii=False, indent=2, allow_nan=False)
            stream.write("\n")

    make_case(folder/"case")
    base = api.load_request(HERE/"box.json")
    save("box.json", base)
    save("study.json", json.loads((HERE/"study.json").read_text(encoding="utf-8")))
    save("validate.json", api.derive(base, operation="validate", run_id="v01", output_dir="runs/v01"))
    save("variant.json", api.derive(base, case_id="box-02", run_id="r02", output_dir="runs/r02"))
    save("check.json", api.check_request("runs/r01", scope="bundle", case_id=base["case_id"],
                                         run_id="c01", output_dir="runs/c01"))
    print(folder.resolve())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    prepare(parser.parse_args().folder)
