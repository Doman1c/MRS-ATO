"""Simulation-only LCModel files, sharing the historical executable wrapper."""
from dataclasses import dataclass
import os
from pathlib import Path
import re
import subprocess
from time import perf_counter

import numpy as np

from .fid import lcmodel_fid
from .metrics import spectral_fidelity


@dataclass(frozen=True)
class Fit:
    status: str
    rows: dict
    seconds: float
    snr: float | None = None
    fwhm_ppm: float | None = None
    relative_residual: float | None = None
    shift_ppm: float | None = None
    reason: str = ""


def lc_path(path):
    path = Path(path).resolve()
    if os.name == "nt":
        path = f"/mnt/{path.drive[0].lower()}/{path.as_posix()[3:]}"
    return str(path)


def control_name(path):
    return "'" + lc_path(path).replace("'", "''") + "'"


def pair_lines(signal):
    return "".join(f"{value.real:15.6e}{value.imag:15.6e}\n" for value in signal)


def write_basis(path, basis, edit):
    g = basis.grid
    pairs = [(name, fid) for name,fid in zip(basis.names,basis.design(edit)) if np.any(fid)]
    with path.open("x",encoding="ascii",newline="\n") as out:
        out.write(f" $SEQPAR\n FWHMBA={2/g.hz_per_ppm:.9f}, HZPPPM={g.hz_per_ppm:.9f}, ECHOT={g.te_ms},\n"
                  f" SEQ='MEGAPRESS'\n $END\n $BASIS1\n IDBASI='MRS-ATO Phase 3A {edit}',\n"
                  f" FMTBAS='(2E15.6)', BADELT={g.dwell_s:.9f}, NDATAB={g.points}\n $END\n")
        for name,fid in pairs:
            out.write(f" $NMUSED\n XTRASH=0.\n $END\n $BASIS\n ID='{name}', METABO='{name}',\n"
                      " CONC=1., TRAMP=1., VOLUME=1., ISHIFT=0\n $END\n")
            out.write(pair_lines(np.fft.fft(lcmodel_fid(fid,g))))


def write_raw(path, fid, g):
    with path.open("x",encoding="ascii",newline="\n") as out:
        out.write(f" $SEQPAR\n ECHOT={g.te_ms}, SEQ='MEGAPRESS', HZPPPM={g.hz_per_ppm:.9f},\n"
                  f" NUNFIL={g.points}, DELTAT={g.dwell_s:.9f}\n $END\n $NMID\n"
                  " ID='PHASE 3A SYNTHETIC', FMTDAT='(2E15.6)', VOLUME=1., TRAMP=1.\n $END\n")
        out.write(pair_lines(lcmodel_fid(fid,g)))


def write_control(path, prefix, basis_file, grid, edit):
    combinations = ["Cr+PCr", "NAA+NAAG", "Glu+Gln"]
    if edit == "DIFF":
        combinations.append("GABA+MM30")
    items = [" $LCMODL", " KEY=210387309", " LTABLE=7, LCOORD=9, LPRINT=6",
             f" TITLE='Phase 3A synthetic {edit}'", f" FILBAS={control_name(basis_file)}",
             " PPMST=4.20, PPMEND=0.20, DOWS=F, NSIMUL=0, NOBASE=F, DKNTMN=0.15",
             " PPMSHF=0., FIXSHF=T",
             " SPTYPE='mega-press-3'", f" HZPPPM={grid.hz_per_ppm:.9f}, DELTAT={grid.dwell_s:.9f}",
             f" NCOMBI={len(combinations)}"]
    for i,label in enumerate(combinations,1):
        items.append(f" CHCOMB({i})='{label}'")
    for field,ext in (("FILRAW",".RAW"),("FILPS",".ps"),("FILTAB",".table"),("FILCOO",".coord"),("FILPRI",".print")):
        items.append(f" {field}={control_name(prefix.with_suffix(ext))}")
    with path.open("x",encoding="ascii",newline="\n") as out:
        out.write("\n".join([*items," $END",""]))


def parse_results(prefix, seconds):
    table = prefix.with_suffix(".table").read_text(encoding="ascii",errors="replace")
    coord = prefix.with_suffix(".coord").read_text(encoding="ascii",errors="replace")
    pattern = r"^\s*([-+\d.Ee]+)\s+(\d+)%\s+[-+\d.Ee]+\s+(\S+)\s*$"
    rows = {k:(float(a),int(p)) for a,p,k in re.findall(pattern,table,re.M)}
    diagnostics = re.search(r"FWHM\s*=\s*([\d.]+)\s*ppm\s*S/N\s*=\s*([\d.]+)",coord)
    shift = re.search(r"Data shift\s*=\s*([-+\d.]+)\s*ppm",table)
    n_match = re.search(r"(\d+) points on ppm-axis",coord)
    if not rows or not diagnostics or not n_match:
        raise ValueError("No concentration table or fit diagnostics.")
    def points(marker):
        block = coord.split(marker,1)[1].splitlines()[1:]
        n = int(n_match[1]); lines = (n+9)//10
        return np.fromstring(" ".join(block[:lines]),sep=" ")[:n]
    data, fitted = points("NY phased data points follow"), points("NY points of the fit to the data follow")
    if data.size!=int(n_match[1]) or fitted.size!=data.size:
        raise ValueError("Inconsistent fitted data coordinates.")
    return Fit("success",rows,seconds,float(diagnostics[2]),float(diagnostics[1]),spectral_fidelity(fitted,data),
               float(shift[1]) if shift else None)


def fit(folder, fid, basis_path, grid, edit, wrapper):
    folder.mkdir(parents=True,exist_ok=False)
    prefix = folder / edit
    write_raw(prefix.with_suffix(".RAW"),fid,grid)
    control = prefix.with_suffix(".control")
    write_control(control,prefix,basis_path,grid,edit)
    command = ["bash",lc_path(wrapper),lc_path(control),lc_path(prefix)]
    if os.name == "nt":
        command = ["wsl.exe","--exec",*command]
    start = perf_counter()
    try:
        with (folder/"execution.log").open("xb") as log:
            result = subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,timeout=120,check=False)
        elapsed = perf_counter()-start
        if result.returncode:
            return Fit("failure",{},elapsed,reason=f"LCModel wrapper exit {result.returncode}")
        return parse_results(prefix,elapsed)
    except (OSError,ValueError,IndexError,subprocess.TimeoutExpired) as error:
        return Fit("failure",{},perf_counter()-start,reason=str(error))
