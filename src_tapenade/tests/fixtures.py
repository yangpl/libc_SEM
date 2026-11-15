"""Small synthetic inputs for the standalone Tapenade regression suite."""
import math
import struct
from pathlib import Path

def write_case(directory):
    """Small elastic case with a time-varying source and off-node acquisition."""
    directory = Path(directory)
    for name, value in (("rho", 1800.), ("vp", 1800.), ("vs", 900.)):
        (directory / (name + ".bin")).write_bytes(struct.pack("=525f", *([value]*525)))
    wavelet = [1.e8*(1-2*(math.pi*20*(i*.001-.04))**2)*math.exp(-(math.pi*20*(i*.001-.04))**2) for i in range(160)]
    (directory / "wavelet.bin").write_bytes(struct.pack("=160f", *wavelet))
    (directory / "acqui.txt").write_text("80 95 0 0 0 0\n35 40 0 0 0 1\n35 170 0 0 0 1\n")
    return ["n1=21", "n2=25", "d1=10", "d2=10", "ne1=4", "ne2=4", "N=4",
            "nt=160", "dt=.001", "freqmax=50", "rhofile=rho.bin", "vpfile=vp.bin",
            "vsfile=vs.bin", "wltfile=wavelet.bin", "topofile=topo.txt", "acquifile=acqui.txt"]

