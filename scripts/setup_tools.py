#!/usr/bin/env python3
"""Provision the pinned DDA example tools under .local/ on x86-64 Debian 12.

With no tags, set up Comet and every release in tools.lock.json. Individual
Percolator tags can be supplied to shorten setup. Never installs system-wide.
The standalone result summary does not import or require this script.
"""

import argparse
import json
import os
import platform
import shutil
import subprocess
import tarfile
import zipfile
from pathlib import Path
from tempfile import NamedTemporaryFile

from run_example import LOCAL, sha256

LOCK = json.loads(Path(__file__).with_name("tools.lock.json").read_text())
EIGEN_COMMIT = "3147391d946bb4b6c68edd901f2add6ac1f31f8c"


def download(spec, destination):
    """Fetch a locked artifact and atomically publish only verified bytes."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_file() and sha256(destination) == spec["sha256"]:
        return destination
    with NamedTemporaryFile(dir=destination.parent, delete=False) as tmp:
        partial = Path(tmp.name)
    try:
        subprocess.run(["curl", "--retry", "3", "--fail", "--silent", "--show-error",
                        "--location", spec["url"], "--output", partial], check=True)
        if sha256(partial) != spec["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {spec['url']}")
        partial.replace(destination)
    finally:
        partial.unlink(missing_ok=True)
    return destination


def unpack_debs(section, directory):
    """Extract a pinned runtime/build sysroot without invoking package scripts."""
    for spec in LOCK[section]:
        package = download(spec, directory / Path(spec["url"]).name)
        subprocess.run(["dpkg-deb", "-x", package, directory], check=True)


def percolator_package(tag):
    """Use only the Percolator deb in bundled releases (other tools are optional)."""
    spec = LOCK["percolator"][tag]
    directory = LOCAL / "percolator" / tag
    archive = download(spec, directory / Path(spec["url"]).name)
    package = archive
    if archive.suffix in {".gz", ".zip"}:
        if archive.suffix == ".gz":
            with tarfile.open(archive) as bundle:
                member, = (m for m in bundle if m.isfile() and Path(m.name).match("percolator-v*.deb"))
                package = directory / Path(member.name).name
                with bundle.extractfile(member) as src, package.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
        else:
            with zipfile.ZipFile(archive) as bundle:
                member, = (n for n in bundle.namelist() if Path(n).match("percolator-v*.deb"))
                package = directory / Path(member).name
                with bundle.open(member) as src, package.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
    dest = directory / "pkg"
    subprocess.run(["dpkg-deb", "-x", package, dest], check=True)
    executable = dest / "usr/bin/percolator"
    if tag >= "rel-3-08":
        # These official binaries target Ubuntu 24.04. Keep its loader and
        # libraries private to this single process, including on older hosts.
        lib = LOCAL / "noble/usr/lib/x86_64-linux-gnu"
        return [lib / "ld-linux-x86-64.so.2", "--library-path", lib, executable]
    return [executable]


def check_commit(repo, expected):
    commit = subprocess.check_output(["git", "-C", repo, "rev-parse", "HEAD"], text=True).strip()
    if commit != expected:
        raise ValueError(f"Expected {repo} at {expected}, found {commit}")


def build_percolator(tag, jobs):
    """Build source-only tags; XML_SUPPORT controls PIN *input* on these tags.

    Their native POUT writer works with XML_SUPPORT=OFF. The example runner
    exercises the writer after checking for --xmloutput in the compiled CLI.
    """
    source = LOCAL / "src" / tag
    source.parent.mkdir(parents=True, exist_ok=True)
    if not source.exists():
        subprocess.run(["git", "-c", "advice.detachedHead=false", "clone", "--depth=1",
                        "--branch", tag, "https://github.com/percolator/percolator.git",
                        source], check=True)
    check_commit(source, LOCK["sources"][tag])
    build = LOCAL / "build" / tag
    build.mkdir(parents=True, exist_ok=True)
    prefix = LOCAL / "debian/usr"
    cmake = prefix / "bin/cmake"
    env = dict(os.environ, LD_LIBRARY_PATH=str(prefix / "lib/x86_64-linux-gnu"))
    configure = [cmake, "-S", source, "-B", build, "-DCMAKE_BUILD_TYPE=Release",
                 "-DWITHOUT_GTEST=ON", "-DNO_TESTS=ON", "-DTARGET_ARCH=amd64",
                 "-DXML_SUPPORT=OFF", "-DCMAKE_EXPORT_NO_PACKAGE_REGISTRY=ON",
                 "-DFETCHCONTENT_UPDATES_DISCONNECTED=ON",
                 f"-DCMAKE_PREFIX_PATH={prefix}", f"-DBOOST_ROOT={prefix}"]
    log_path = build / "build.log"
    with log_path.open("w") as log:
        try:
            subprocess.run(configure, stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
            if tag != "rel-3-07":
                check_commit(build / "_deps/eigen-src", EIGEN_COMMIT)
            subprocess.run([cmake, "--build", build, "--target", "percolator", "--parallel", str(jobs)],
                           stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"Build failed; see {log_path}") from exc
    return [build / "src/percolator"]


def main():
    tags = sorted(set(LOCK["percolator"]) | set(LOCK["sources"]))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tags", nargs="*", metavar="TAG", help="e.g. rel-3-05 rel-4-00-01")
    parser.add_argument("--jobs", type=int, default=4, help="concurrent C++ compilation jobs")
    args = parser.parse_args()
    selected = args.tags or tags
    if set(selected) - set(tags):
        parser.error("valid tags are " + ", ".join(tags))
    if args.jobs < 1:
        parser.error("jobs must be positive")
    if (platform.system(), platform.machine()) != ("Linux", "x86_64"):
        parser.error("these example binaries require x86-64 Linux")
    comet = download(LOCK["comet"], LOCAL / "bin/comet")
    comet.chmod(0o755)
    if any(t in LOCK["sources"] for t in selected):
        unpack_debs("debian_build", LOCAL / "debian")
    if any(t in LOCK["percolator"] and t >= "rel-3-08" for t in selected):
        unpack_debs("ubuntu_runtime", LOCAL / "noble")
    commands = LOCAL / "commands"
    commands.mkdir(parents=True, exist_ok=True)
    for tag in selected:
        print(f"Preparing {tag}", flush=True)
        if tag in LOCK["sources"]:
            command = build_percolator(tag, args.jobs)
        else:
            command = percolator_package(tag)
        command = [str(arg) for arg in command]
        probe = subprocess.run(command + ["--help"], capture_output=True, text=True)
        banner = probe.stdout + probe.stderr
        if "--results-peptides" not in banner:
            raise RuntimeError(f"{tag} did not start: {banner[:400]}")
        (commands / f"{tag}.json").write_text(json.dumps(command) + "\n")
        print("  " + banner.splitlines()[0], flush=True)


if __name__ == "__main__":
    main()
