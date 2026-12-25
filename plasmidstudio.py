#!/usr/bin/env python3
"""Launch the PlasmidStudio viewer.

    python plasmidstudio.py [--port 8765] [--no-browser]

The server binds to the loopback interface only, so the sequence you open
never leaves this machine.  This same entry point is what a PyInstaller
build wraps, which is why the argument handling lives here and not in the
server module.
"""

from __future__ import annotations

import argparse
import sys


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="plasmidstudio",
        description="Local plasmid map viewer and restriction analysis.",
    )
    parser.add_argument(
        "--port", type=int, default=8765,
        help="port on 127.0.0.1 to listen on (default: 8765)",
    )
    parser.add_argument(
        "--no-browser", action="store_true",
        help="do not open a browser window on start",
    )
    args = parser.parse_args(argv)

    from app.server import serve

    try:
        serve(port=args.port, open_browser=not args.no_browser)
    except OSError as exc:
        print(f"could not start on port {args.port}: {exc}", file=sys.stderr)
        print("another copy may already be running; try --port 8766",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
