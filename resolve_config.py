from pathlib import Path
import argparse
import os
import re
import json

parser = argparse.ArgumentParser()

parser.add_argument("--templates", required=True)
parser.add_argument("--output", required=True)

parser.add_argument("--analysis-root", required=True)
parser.add_argument("--input-root", required=True)
parser.add_argument("--database-root", required=True)
parser.add_argument("--prokka-root", required=True)

parser.add_argument("--gbk-root")
parser.add_argument("--raw-fasta-root")

args = parser.parse_args()

mapping = {
    "ANALYSIS_ROOT": args.analysis_root,
    "INPUT_ROOT": args.input_root,
    "DATABASE_ROOT": args.database_root,
    "PROKKA_ROOT": args.prokka_root,
    "EXTERNAL_GBK_ROOT": args.gbk_root,
    "EXTERNAL_RAW_FASTA_ROOT":
        args.raw_fasta_root
}

mapping = {
    k:str(Path(v).expanduser().resolve())
    for k,v in mapping.items()
    if v
}

pattern = re.compile(r"\$\{([A-Z_]+)\}")

def resolve(value):

    if isinstance(value, dict):
        return {
            k:resolve(v) for k,v in value.items()
        }

    if isinstance(value, list):
        return [resolve(v) for v in value]

    if isinstance(value, str):
        return pattern.sub(
            lambda m:mapping.get(
                m.group(1),m.group(0)
            ),
            value
        )

    return value

src = Path(args.templates)
out = Path(args.output)

out.mkdir(parents=True, exist_ok=True)

for p in sorted(src.glob("*.template")):

    target = out/p.name.removesuffix(".template")

    if target.suffix == ".json":

        original = json.loads(p.read_text())
        converted = resolve(original)

        assert len(converted["markers"]) == 28

        target.write_text(
            json.dumps(
                converted,
                indent=2,
                ensure_ascii=False
            )+"\n"
        )

    else:

        target.write_text(
            resolve(p.read_text())
        )

    remaining = sorted(set(
        pattern.findall(target.read_text())
    ))

    print("GENERATED:", target.name)

    if remaining:
        print("UNRESOLVED:", remaining)

print("PASS: configuration rendering completed")
print("Runtime dependency validation is separate.")
