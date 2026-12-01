"""Cross-check for M2 (spec section 14): every entry of a process library loads in Tellurium.

Each `// @process` entry is valid Antimony on its own (spec section 5). This script splits a library file into its
entries and loads each one with Tellurium: first as Antimony -> SBML, then as a libRoadRunner model, which also
checks that the rate law refers only to defined symbols. Placeholder species that appear only in a rate law (for
example Y in A_KILL) are undefined in plain Antimony, so they are declared as species before loading.

Usage: python check_library_tellurium.py LIBRARY.ant [LIBRARY.ant ...]
Exit code 0 if every entry loads, 1 otherwise. Needs: pip install tellurium
"""
import re
import sys

import tellurium as te


def entries(path):
    """Yields (id, first line, text) for each entry of a library file."""
    current, start, lines = None, 0, []
    with open(path, encoding="utf-8") as f:
        for n, line in enumerate(f, 1):
            m = re.match(r"\s*//\s*@process\s+(\S+)", line)
            if m:
                if current:
                    yield current, start, "".join(lines)
                current, start, lines = m.group(1), n, []
            if current:
                lines.append(line)
    if current:
        yield current, start, "".join(lines)


def undefined_rate_symbols(text):
    """Names in the rate law that nothing in the entry defines (placeholders such as Y in A_KILL)."""
    reaction = re.search(r"^\s*\w+\s*:(.*?)(=>|->)(.*?);(.*)$", text, re.M)
    if not reaction:
        return []
    lhs, _, rhs, rate = reaction.groups()
    defined = set(re.findall(r"[A-Za-z_]\w*", lhs + " " + rhs))
    defined |= set(re.findall(r"^\s*([A-Za-z_]\w*)\s*=", text, re.M))
    defined |= set(re.findall(r"([A-Za-z_]\w*)\s*=", text))
    functions = {"exp", "log", "sqrt", "pow", "abs", "min", "max"}
    used = re.findall(r"[A-Za-z_]\w*", rate.split("//")[0])
    return sorted({u for u in used if u not in defined and u not in functions})


def main(paths):
    failures = 0
    total = 0
    for path in paths:
        for pid, line, text in entries(path):
            total += 1
            extra = undefined_rate_symbols(text)
            # Declare placeholders as species; give them and the compartments a value so the model can load.
            prelude = "".join(f"species {s}; {s} = 1\n" for s in extra)
            for comp in set(re.findall(r"\bin\s+([A-Za-z_]\w*)", text)):
                prelude += f"compartment {comp} = 1\n"
            model = "model entry\n" + prelude + text + "\nend\n"
            try:
                te.loada(model)
            except Exception as e:  # noqa: BLE001 - report every failure, keep going
                failures += 1
                msg = str(e).strip().splitlines()[0] if str(e).strip() else type(e).__name__
                print(f"FAIL {path}:{line}: {pid}: {msg}")
    print(f"{total - failures} of {total} entries load in Tellurium {te.__version__}")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1:]))
