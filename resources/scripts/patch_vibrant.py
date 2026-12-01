#!/usr/bin/env python3
"""Write a copy of VIBRANT_run.py whose final cleanup deletions finish
before VIBRANT writes its merged result tables.

in : path to the installed VIBRANT_run.py, an output directory
out: <outdir>/VIBRANT_run.py (patched, executable) and <outdir>/scripts, a
     link to the installed scripts/ folder next to VIBRANT_run.py

Why: VIBRANT 1.2.1 (VIBRANT_run.py lines 377-381) starts five
`rm <out>/VIBRANT_<table>*<base>*` commands with subprocess.Popen and never
waits for them, then immediately writes the merged tables, e.g.
VIBRANT_AMG_individuals_<base>.tsv, whose names match those same patterns.
When the rm's folder listing is slow (large output folders on network
storage), it sees the new file and deletes it, and VIBRANT dies at line 650
with FileNotFoundError. On WF18 this hit 11 of 115 assemblies, and one
assembly failed all three attempts.

The patch replaces subprocess.Popen with subprocess.run on exactly those
five lines, so each rm completes first. Commands, files deleted and results
are unchanged. It fails, writing nothing, unless all five lines are found
exactly once, so a different VIBRANT version is never run half-patched.

VIBRANT locates its helper scripts as <folder of VIBRANT_run.py>/scripts,
so the copy gets a link to the installed scripts/ folder.
"""
import os
import stat
import sys

TABLES = ["annotations", "results", "normalized", "AMG", "genbank_table"]
OLD = "subprocess.Popen('rm '+str(out_folder)+'VIBRANT_{}*' + base + '* 2>/dev/null', shell=True)"
NEW = "subprocess.run('rm '+str(out_folder)+'VIBRANT_{}*' + base + '* 2>/dev/null', shell=True)"


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: patch_vibrant.py <installed VIBRANT_run.py> <outdir>")
    src, outdir = sys.argv[1], sys.argv[2]
    with open(src) as fh:
        text = fh.read()
    for t in TABLES:
        n = text.count(OLD.format(t))
        if n != 1:
            sys.exit(f"patch_vibrant: expected 1 line removing VIBRANT_{t}* "
                     f"in {src}, found {n}; not patching this VIBRANT version")
        text = text.replace(OLD.format(t), NEW.format(t))
    scripts = os.path.join(os.path.dirname(os.path.abspath(src)), "scripts")
    if not os.path.isdir(scripts):
        sys.exit(f"patch_vibrant: {scripts} not found")
    os.makedirs(outdir, exist_ok=True)
    dst = os.path.join(outdir, "VIBRANT_run.py")
    with open(dst, "w") as fh:
        fh.write(text)
    os.chmod(dst, os.stat(src).st_mode | stat.S_IXUSR)
    link = os.path.join(outdir, "scripts")
    if os.path.lexists(link):
        os.remove(link)
    os.symlink(scripts, link)
    print(f"patch_vibrant: {dst}: {len(TABLES)} cleanup rm calls now wait "
          f"(VIBRANT_{{{','.join(TABLES)}}}*); scripts -> {scripts}")


if __name__ == "__main__":
    main()
