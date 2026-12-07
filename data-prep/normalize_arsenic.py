"""Build arsenic/data.json from the XDI files exported from the CLS XAS Database.

Usage:  python normalize_arsenic.py [bundle.json] [out.json]

Input: cls_arsenic_xdi_bundle.json, a list of {compound, id, file, text} records, where text is the
XDI file that xasdb.lightsource.ca exports for one arsenic K-edge spectrum (File > Save XDI File).

For every spectrum:
  1. Take the transmission column (Mutrans) as measured.
  2. E0 = energy of the maximum first derivative between 11855 and 11885 eV, after 5-point
     quadratic (Savitzky-Golay) smoothing.
  3. Pre-edge: straight line fitted from the first point to E0 - 30 eV.
  4. Post-edge: quadratic fitted from E0 + 100 eV to the last point.
  5. Edge step = post-edge minus pre-edge at E0. Normalized = (mu - pre-edge) / step.
  6. Flatten above E0 by subtracting (post-edge - pre-edge) / step and adding 1.
Energies are stored in meV and absorption in units of 1e-4, both as integers.
"""
import collections
import json
import pathlib
import re
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
SRC = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "cls_arsenic_xdi_bundle.json"
OUT = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "arsenic" / "data.json"

# Browsing groups (added for this explorer; not part of the CLS database)
GROUPS = {
    "AsV": ["Adamite", "Annabergite", "Arsenic (V) Oxide", "Berzeliite", "Calcium Arsenate", "Disodium Hydrogen Arsenate",
            "Ferric Arsenate", "Mimetite", "Potassium Aresenate", "Scorodite", "Silver Arsenate", "Trisodium Arsenate", "Yukonite"],
    "AsIII": ["Arsenic (III) Oxide", "Arsenolite", "Sodium Arsenite", "Sodium Meta Arsenite", "Tooeleite", "Arsenite Adsorbed on Ferrihydrite"],
    "Sulfide": ["Arsenic (III) Sulfide", "Orpiment", "Realgar", "Enargite"],
    "Arsenide": ["Arsenopyrite", "Cobaltite", "Gersdorffite", "Loellingite", "Nickeline", "Skutterudite", "Gallium Arsenide", "Indium Arsenide", "Arsenic Metal"],
    "Organic": ["Arseno Betaine", "Dimethylarsinic Acid", "Disodium Methyl Arsenate", "Monomethylarsonic Acid", "Tetramethyl Arsonium Iodide", "Trimethylarsine Oxide"],
}
GROUP = {name: g for g, names in GROUPS.items() for name in names}
BEAMLINE = {"BIOXAS-S": "BioXAS", "Beamline for Materials Measurement (BMM)": "BMM", "BM08-LISA": "LISA", "BM08-GILDA": "GILDA",
            "2-3": "SSRL 2-3", "4-1": "SSRL 4-1", "IDEAS": "IDEAS", "HXMA": "HXMA"}


def parse_xdi(text):
    header, rows = {}, []
    for line in text.splitlines():
        if line.startswith("#"):
            m = re.match(r"([A-Za-z_]+\.[A-Za-z0-9_]+)\s*:\s*(.*)", line[1:].strip())
            if m:
                header[m.group(1)] = m.group(2).strip()
        elif line.strip():
            try:
                rows.append([float(v) for v in line.split()])
            except ValueError:
                pass
    return header, np.array(rows)


def smoothed_derivative(energy, mu):
    kernel = np.array([-3, 12, 17, 12, -3]) / 35.0
    smooth = mu.copy()
    smooth[2:-2] = np.convolve(mu, kernel, mode="valid")
    return np.gradient(smooth, energy)


def normalize(energy, mu):
    deriv = smoothed_derivative(energy, mu)
    window = (energy > 11855) & (energy < 11885)
    e0 = energy[window][np.argmax(deriv[window])]
    pre = energy <= e0 - 30.0
    post = energy >= e0 + 100.0
    pre_fit = np.polyfit(energy[pre] - e0, mu[pre], 1)
    post_fit = np.polyfit(energy[post] - e0, mu[post], 2)
    step = np.polyval(post_fit, 0) - np.polyval(pre_fit, 0)
    norm = (mu - np.polyval(pre_fit, energy - e0)) / step
    flat = norm.copy()
    above = energy >= e0
    flat[above] = norm[above] - (np.polyval(post_fit, energy[above] - e0) - np.polyval(pre_fit, energy[above] - e0)) / step + 1
    return float(e0), float(step), flat


def temperature(t):
    return "room temperature" if t.replace(".", "").strip().lower() == "rt" else re.sub(r"(\d)\s*K", r"\1 K", t)


def doi_url(d):
    d = d.strip()
    return "" if not d else (d if d.startswith("http") else "https://doi.org/" + d)


def main():
    bundle = json.loads(SRC.read_text(encoding="utf-8"))
    per_compound = collections.Counter(b["compound"] for b in bundle)
    assert set(per_compound) == set(GROUP), set(per_compound) ^ set(GROUP)
    records = []
    for b in bundle:
        h, table = parse_xdi(b["text"])
        columns = [h.get("Column.%d" % i) for i in range(1, table.shape[1] + 1)]
        energy, mu = table[:, 0], table[:, columns.index("Mutrans")]
        e0, step, flat = normalize(energy, mu)
        sid = h["Sample.id"]
        note = ""
        if b["compound"] == "Indium Arsenide":
            note = "E0 is %.1f eV, about 12 eV above the gallium arsenide spectra. Treat the energy scale of this file with caution." % e0
        if b["compound"] == "Potassium Aresenate":
            note = "The compound name is spelled as CLS lists it."
        many = per_compound[b["compound"]] > 1
        records.append(dict(
            id=sid, compound=b["compound"], group=GROUP[b["compound"]], formula=h["Sample.formula"],
            label=b["compound"] + (" · %s · %s" % (BEAMLINE[h["Beamline.name"]], sid) if many else ""),
            facility=h["Facility.name"], beamline=h["Beamline.name"], bl=BEAMLINE[h["Beamline.name"]],
            temp=temperature(h["Sample.temperature"]), prep=h["Sample.prep"], date=h["Scan.start_time"], scan=h["Scan.number"],
            authors=h["Publication.authors"], affil=h["Publication.affiliation"], doi=doi_url(h.get("Publication.DOI", "")),
            license=h["Scan.license"], mono=h.get("Mono.name", ""), detector=h["Beamline.detector"], sref=h.get("Sample.reference", ""),
            hasRef=("Irefer" in columns) or ("Murefer" in columns), e0=round(e0, 2), step=round(step, 4), note=note,
            e=[int(round(v * 1000)) for v in energy], mu=[int(round(v * 10000)) for v in flat]))
    assert len({r["id"] for r in records}) == len(records)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("[\n" + ",\n".join(json.dumps(r, ensure_ascii=False, separators=(",", ":")) for r in records) + "\n]\n", encoding="utf-8")
    print("wrote", OUT, len(records), "spectra,", len(per_compound), "compounds")


if __name__ == "__main__":
    main()
