"""Framework-aligned H3 error on crystallographic VHHs binding GFP or lysozyme."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from inputs import source, OUT, CACHE

CASES = [
    ("3K1K", "C", "GFP"),
    ("3OGO", "E", "GFP"),
    ("1MEL", "A", "lysozyme"),
    ("1JTT", "A", "lysozyme"),
    ("1ZVY", "A", "lysozyme"),
]


def align(x, y, framework):
    a = x[framework].mean(0)
    b = y[framework].mean(0)
    u, _, v = np.linalg.svd((x[framework] - a).T @ (y[framework] - b))
    correction = np.diag([1, 1, np.linalg.det(u @ v)])
    return (x - a) @ u @ correction @ v + b


def main():
    import torch
    from anarcii import Anarcii
    from ImmuneBuilder import NanoBodyBuilder2
    from ImmuneBuilder.util import get_encoding
    from ImmuneBuilder.NanoBodyBuilder2 import Nanobody

    torch.set_num_threads(2)
    numberer = Anarcii(seq_type="antibody", cpu=True, ncpu=2)
    records = []
    cases = []
    for pdb, chain, antigen in CASES:
        path = source(f"https://files.rcsb.org/download/{pdb}.cif")
        d = MMCIF2Dict(path)
        residues = [
            r
            for r in MMCIFParser(QUIET=True).get_structure(pdb, path)[0][chain]
            if r.id[0] == " " and "CA" in r
        ]
        seq = "".join(seq1(r.resname) for r in residues)
        full = d["_entity_poly.pdbx_seq_one_letter_code_can"][
            next(
                i
                for i, s in enumerate(d["_entity_poly.pdbx_strand_id"])
                if chain in s.split(",")
            )
        ].replace("\n", "")
        if seq not in full:
            continue
        numbering = numberer.number([(pdb, seq)])[pdb]
        numbered = [(pos, aa) for pos, aa in numbering["numbering"] if aa != "-"]
        subseq = "".join(a for _, a in numbered)
        start = seq.index(subseq)
        coords = np.stack(
            [r["CA"].coord for r in residues[start : start + len(subseq)]]
        )
        positions = np.asarray([pos[0] for pos, _ in numbered])
        loop = (positions >= 105) & (positions <= 117)
        framework = ~(
            loop
            | ((positions >= 27) & (positions <= 38))
            | ((positions >= 56) & (positions <= 65))
        )
        from Bio.Align import PairwiseAligner

        aligner = PairwiseAligner(
            mode="global",
            match_score=1,
            mismatch_score=0,
            open_gap_score=-2,
            extend_gap_score=-0.5,
        )

        def identity(other):
            aligned = aligner.align(subseq, other)[0]
            return aligned.counts().identities / aligned.shape[1]

        family = next((fam for _, s, _, _, _, fam in cases if identity(s) >= 0.90), pdb)
        cases.append((pdb, subseq, coords, loop, framework, family))
        records.append(
            [
                pdb,
                chain,
                antigen,
                d["_refine.ls_d_res_high"][0],
                len(subseq),
                loop.sum(),
                family,
            ]
        )
    pd.DataFrame(
        records,
        columns=[
            "pdb",
            "chain",
            "antigen",
            "resolution_A",
            "domain_length",
            "H3_length",
            "domain_family_90pct",
        ],
    ).to_csv(OUT / "structures.csv", index=False)
    for i in range(1, 5):
        name = f"nanobody_model_{i}"
        source(f"https://zenodo.org/records/7258553/files/{name}?download=1", name)
    model = NanoBodyBuilder2(weights_dir=str(CACHE))
    rows = []
    for pdb, seq, y, loop, fw, family in cases:
        with torch.no_grad():
            enc = torch.tensor(
                get_encoding({"H": seq, "L": ""}, "H"),
                device=model.device,
                dtype=torch.get_default_dtype(),
            )
            ensemble = Nanobody({}, [m(enc, seq) for m in model.models.values()])
            pred = ensemble.atoms[ensemble.ranking[0]][:, 0].cpu().numpy()
            uncertainty = ensemble.error_estimates.mean(0).cpu().numpy()
        diff = align(pred, y, fw) - y
        rows.append(
            [
                pdb,
                family,
                np.sqrt(np.mean(np.sum(diff[loop] ** 2, axis=1))),
                np.sqrt(uncertainty[loop].mean()),
            ]
        )
    df = pd.DataFrame(
        rows,
        columns=[
            "pdb",
            "domain_family_90pct",
            "observed_H3_RMSD_A",
            "ensemble_H3_spread_A",
        ],
    )
    df.to_csv(OUT / "loop_errors.csv", index=False)
    plt.scatter(df.ensemble_H3_spread_A, df.observed_H3_RMSD_A)
    for r in df.itertuples():
        plt.annotate(
            r.pdb,
            (r.ensemble_H3_spread_A, r.observed_H3_RMSD_A),
            xytext=(3, 3),
            textcoords="offset points",
        )
    plt.margins(x=0.18, y=0.12)
    plt.xlabel("Ensemble H3 spread (Å)")
    plt.ylabel("Framework-aligned H3 RMSD (Å)")
    plt.tight_layout()
    plt.savefig(OUT / "confidence_vs_error.png", dpi=160)


if __name__ == "__main__":
    main()
