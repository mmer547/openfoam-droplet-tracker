"""Machine interface. stdout always carries one JSON document."""
import argparse
import json
import os
import sys

from . import api
from .contracts import OPERATIONS, schema
from .execution import intake


class Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def command(argv):
    parser = Parser(add_help=False, allow_abbrev=False)
    parser.add_argument("command", choices=(*OPERATIONS, "schema", "capabilities"))
    parser.add_argument("input", nargs="?")
    parser.add_argument("--operation", choices=OPERATIONS)
    parser.add_argument("--tracking-id")
    parser.add_argument("--policy")
    parser.add_argument("--parent")
    parser.add_argument("--reason")
    parser.add_argument("--retry-of")
    parser.add_argument("--replay-of")
    parser.add_argument("--set", action="append", default=[])
    parser.add_argument("--timeout", type=float)
    parser.add_argument("--json", action="store_true")
    a = parser.parse_args(argv)
    if a.command == "schema" and a.input:
        return schema(a.input, a.operation), 0
    if a.command == "capabilities" and not a.input:
        return api.capabilities(), 0
    if a.command not in OPERATIONS or not a.input or a.operation:
        raise ValueError("Expected capabilities, schema NAME, or validate/run/check REQUEST")
    request = api.load_request(a.input, tracking_id=a.tracking_id)
    outcome = getattr(api, a.command)(request, tracking_id=a.tracking_id, invocation="cli "+a.command,
                                     policy=a.policy, parent=a.parent, reason=a.reason, retry_of=a.retry_of,
                                     overrides=a.set, timeout=a.timeout, replay_of=a.replay_of)
    return outcome.document, outcome.exit_code


def main(argv):
    try:
        doc, code = command(argv)
    except api.IntakeError as exc:
        doc, code = exc.document, 1
    except (ValueError, OSError) as exc:
        doc, code = intake(str(exc)).document, 1
    if code:
        print(doc.get("message") or doc["errors"][0]["message"], file=sys.stderr)
    data = memoryview((json.dumps(doc, ensure_ascii=False, allow_nan=False)+"\n").encode("utf-8"))
    while data:
        data = data[os.write(1, data):]
    return code


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
