#!/usr/bin/env python3
"""Write a copy of VIBRANT_run.py whose final cleanup deletions finish
before VIBRANT writes its merged result tables.

in : path to the installed VIBRANT_run.py, an output directory
out: <outdir>/VIBRANT_run.py (patched, executable)

Why: VIBRANT 1.2.1 (VIBRANT_run.py lines 376-380 in the bioconda build)
starts five `rm <out>/VIBRANT_<table>*<base>*` commands with
subprocess.Popen and never waits for them, then immediately writes the
merged tables, e.g. VIBRANT_AMG_individuals_<base>.tsv (line 390), whose
names match those same patterns. When the rm's folder listing is slow
(large output folders on network storage), it sees the new file and
deletes it, and VIBRANT dies at line 650 with FileNotFoundError. On WF18
this hit 11 of 115 assemblies, and one assembly failed all three attempts.

The patch replaces subprocess.Popen with subprocess.run on exactly those
five lines, so each rm completes first. Commands, files deleted and results
are unchanged. It fails, writing nothing, unless all five lines are found
exactly once, so a different VIBRANT version is never run half-patched.

The copy can run from any folder: the bioconda build finds its databases
through -d/-m (default $VIBRANT_DATA_PATH) and calls its helper scripts
(VIBRANT_annotation.py, VIBRANT_extract_*.py) by name on PATH, not relative
to VIBRANT_run.py. The patch checks both of those before writing the copy.
"""
import os
import shutil
import stat
import sys

TABLES = ["annotations", "results", "normalized", "AMG", "genbank_table"]
OLD = "subprocess.Popen('rm '+str(out_folder)+'VIBRANT_{}*' + base + '* 2>/dev/null', shell=True)"
NEW = "subprocess.run('rm '+str(out_folder)+'VIBRANT_{}*' + base + '* 2>/dev/null', shell=True)"
# The helper the copy must still be able to reach, and how the installed
# script calls it (by bare name, so it is resolved on PATH).
HELPER = "VIBRANT_annotation.py"
HELPER_CALL = "'VIBRANT_annotation.py -x '"


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: patch_vibrant.py <installed VIBRANT_run.py> <outdir>")
    src, outdir = sys.argv[1], sys.argv[2]
    with open(src) as fh:
        text = fh.read()
    if HELPER_CALL not in text:
        sys.exit(f"patch_vibrant: {src} does not call {HELPER} by name; "
                 f"a copy may not find its helper scripts; not patching")
    if shutil.which(HELPER) is None:
        sys.exit(f"patch_vibrant: {HELPER} is not on PATH; not patching")
    for t in TABLES:
        n = text.count(OLD.format(t))
        if n != 1:
            sys.exit(f"patch_vibrant: expected 1 line removing VIBRANT_{t}* "
                     f"in {src}, found {n}; not patching this VIBRANT version")
        text = text.replace(OLD.format(t), NEW.format(t))
    os.makedirs(outdir, exist_ok=True)
    dst = os.path.join(outdir, "VIBRANT_run.py")
    with open(dst, "w") as fh:
        fh.write(text)
    os.chmod(dst, os.stat(src).st_mode | stat.S_IXUSR)
    print(f"patch_vibrant: {dst}: {len(TABLES)} cleanup rm calls now wait "
          f"(VIBRANT_{{{','.join(TABLES)}}}*); {HELPER} from "
          f"{shutil.which(HELPER)}")


if __name__ == "__main__":
    main()
