#!/usr/bin/env python3
"""Run the same commands with two MAFFT installs and fail if any alignment differs.

usage: check_output.py STOCK_MAFFT NEW_MAFFT [--jobs N] [--german]
"""
import argparse
import os
import platform
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
FLIP = str.maketrans("acgtuACGTU", "tgcaaTGCAA")


def read(path):
    records = []
    for line in open(path):
        if line.startswith(">"):
            records.append([line.strip(), ""])
        else:
            records[-1][1] += line.strip().replace("-", "")
    return records


def write(path, records):
    path.write_text("".join(f"{name}\n{seq}\n" for name, seq in records))


def make_inputs(work):
    sdr = read(HERE / "check/homfam_sdr_150.fa")
    ald = read(HERE / "check/homfam_aldosered_150.fa")
    rna = read(HERE / "check/rnasim_60.fa")
    for n in (2, 5, 20, 60, 150):
        write(work / f"sdr{n}.fa", sdr[:n])
        write(work / f"ald{n}.fa", ald[:n])
    for n in (3, 8, 60):
        write(work / f"rna{n}.fa", rna[:n])
    write(work / "rna20short.fa", [[h, s[:400]] for h, s in rna[:20]])
    write(work / "sample.fa", read(HERE / "../fast-mafft-src/test/sample"))
    write(work / "flip.fa", [[h, s.translate(FLIP)[::-1] if i % 3 == 1 else s] for i, (h, s) in enumerate(rna[:20])])
    write(work / "odd.fa", [[h, s[:20] + "U*JO"[i % 4] + s[20:].lower()] for i, (h, s) in enumerate(sdr[:20])])
    write(work / "new.fa", [[h + "_new", s] for h, s in rna[40:46]])
    write(work / "frag.fa", [[h + "_frag", s[200:500]] for h, s in rna[40:46]])
    write(work / "base.fa", rna[:40])
    for name, n, length, script in (("dna300", 300, 1200, "simulate.py"), ("prot400", 400, 300, "simulate_protein.py")):
        with open(work / f"{name}.fa", "w") as out:
            subprocess.run([sys.executable, str(HERE / script), str(n), str(length), "7"], stdout=out, check=True)


def commands():
    every = ["sdr2", "sdr5", "sdr20", "sdr60", "ald2", "ald5", "ald20", "rna3", "rna20short", "sample", "odd"]
    large = ["sdr150", "ald150", "rna60", "flip", "dna300", "prot400"]
    small = ["sdr5", "sdr20", "ald20", "rna3", "rna20short", "sample"]
    few = ["sdr20", "ald20", "rna20short"]
    any_symbol = lambda s: "--anysymbol " if s == "odd" else ""
    for s in every:
        for options in ("--thread 1", "--thread 4", "--auto --thread 1", "--auto --thread 4 --threadit 0"):
            yield f"{any_symbol(s)}{options} {s}.fa"
    for s in large:
        for options in ("--thread 1", "--thread 4"):
            yield f"{options} {s}.fa"
    yield "--auto --thread 1 sdr150.fa"
    yield "--localpair --maxiterate 2 --thread 1 ald60.fa"
    yield "--localpair --maxiterate 2 --thread 1 rna8.fa"
    for s in small:
        for options in ("--localpair --maxiterate 1000", "--globalpair --maxiterate 1000", "--genafpair --maxiterate 1000",
                        "--maxiterate 1000", "--localpair", "--globalpair", "--retree 1", "--nofft", "--nofft --maxiterate 2"):
            yield f"{options} --thread 1 {s}.fa"
    for s in few:
        for options in ("--localpair --maxiterate 16 --lop -1.5 --lep 0.2 --lexp -0.2", "--localpair --maxiterate 16 --weighti 0.5",
                        "--localpair --maxiterate 16 --op 2.5 --ep 0.123", "--localpair --maxiterate 16 --leavegappyregion",
                        "--globalpair --maxiterate 16 --allowshift", "--globalpair --maxiterate 16 --unalignlevel 0.8",
                        "--parttree", "--dpparttree", "--memsave", "--nomemsave", "--reorder", "--clustalout", "--phylipout",
                        "--preservecase", "--ep 0.123 --op 2.0", "--fmodel --maxiterate 2"):
            yield f"{options} --thread 1 {s}.fa"
    for options in ("--bl 45", "--bl 80", "--jtt 100", "--tm 200"):
        yield f"{options} --localpair --maxiterate 16 --thread 1 ald20.fa"
    for options in ("--kimura 1", "--kimura 200"):
        yield f"{options} --localpair --maxiterate 16 --thread 1 rna20short.fa"
    yield "--adjustdirection --thread 1 flip.fa"
    yield "--reorder --anysymbol --nomemsave --adjustdirection --thread 4 flip.fa"
    for options in ("--add new.fa", "--add new.fa --keeplength --reorder", "--addfull new.fa", "--addlong new.fa",
                    "--addfragments frag.fa", "--addfragments frag.fa --keeplength"):
        yield f"{options} --thread 1 base.aln"


def run(mafft, args, work, extra):
    env = {k: v for k, v in os.environ.items() if not k.startswith(("LC_", "LANG", "MAFFT_"))}
    env.update(extra)
    start = time.monotonic()
    done = subprocess.run([mafft, *args.split()], cwd=work, env=env, stdin=subprocess.DEVNULL, capture_output=True)
    return done.returncode, done.stdout, done.stderr, time.monotonic() - start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stock")
    parser.add_argument("new")
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    parser.add_argument("--german", action="store_true", help="also run the new install with LC_ALL=de_DE.UTF-8")
    options = parser.parse_args()
    stock, new = os.path.abspath(options.stock), os.path.abspath(options.new)

    variants = [("normal", {})]
    if platform.machine() in ("x86_64", "AMD64"):
        variants.append(("no AVX2", {"MAFFT_SIMD": "sse2", "MAFFT_LDPVEC": "4", "MAFFT_PDPVEC": "2"}))
    if options.german:
        variants.append(("German", {"LC_ALL": "de_DE.UTF-8"}))
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        make_inputs(work)
        code, aligned, errors, _ = run(stock, "--thread 1 base.fa", work, {})
        if code or not aligned:
            sys.exit(f"stock MAFFT failed:\n{errors.decode(errors='replace')[-2000:]}")
        (work / "base.aln").write_bytes(aligned)

        def check(args):
            code, expected, errors, seconds = run(stock, args, work, {})
            if code or not expected.strip():
                return args, [f"stock MAFFT gave no alignment (exit {code}): {errors.decode(errors='replace')[-300:]}"], seconds, 0.0
            problems, first = [], 0.0
            for name, extra in variants:
                code, got, errors, taken = run(new, args, work, extra)
                first = first or taken
                if code or got != expected:
                    problems.append(f"{name}: exit {code}, {len(got)} bytes, expected {len(expected)}")
            return args, problems, seconds, first

        todo = list(dict.fromkeys(commands()))
        with ThreadPoolExecutor(options.jobs) as pool:
            results = list(pool.map(check, todo))
    failed = [(args, problems) for args, problems, _, _ in results if problems]
    for args, problems in failed:
        print(f"DIFFERENT  mafft {args}\n    " + "\n    ".join(problems))
    print(f"{len(todo)} commands, {len(variants)} settings each ({', '.join(name for name, _ in variants)}): "
          f"{len(todo) - len(failed)} the same, {len(failed)} different")
    for args, _, before, after in sorted(results, key=lambda r: -r[2] - r[3])[:5]:
        print(f"slowest: {before:.1f} s, then {after:.1f} s: mafft {args}")
    print(f"total time with {options.jobs} at once: stock {sum(r[2] for r in results):.0f} s, new {sum(r[3] for r in results):.0f} s")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
