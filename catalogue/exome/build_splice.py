"""Optional build step on a connected workstation, never used in analysis."""

import gzip
import hashlib
import json
import sqlite3
import sys
import urllib.request
from contextlib import closing
from pathlib import Path

import numpy as np
import torch
from openspliceai.train_base.openspliceai import SpliceAI

DATA = Path(__file__).resolve().parents[2] / "acmg_snv" / "data"
REV = "2d2e76d1e6b11d47dd31481cc25476dc700ebc29"
ROOT = f"https://raw.githubusercontent.com/Kuanhao-Chao/OpenSpliceAI/{REV}"
GENES = "PAH GAA HNF1A HNF4A IDUA ACADVL GAMT RPE65 GCK ITGA2B ITGB3".split()
WEIGHTS = [
    "a4838147b4af2e9b19d336f21eeea6bf5af5140ecd33fa3ebdb64b544ea6b547",
    "32120d27b711f4313e5a73dcb1405ea77d1cddeab02709f39348d300d3f0e6de",
    "db74e7948eba498fd55b56a666edf3db8e71068967d71de5e28f1d10c81b529d",
    "b0a3599b5444c8752e22963b52d37f822521a824db3aae16b924fd53ecaeeb51",
    "35bd0ab2598891ed956df886c59e8e9f0ac2879cebede30bbba9887daf8b79d3",
]


def models(folder):
    for seed, sha in enumerate(WEIGHTS, 10):
        name = f"model_400nt_rs{seed}.pt"
        path = folder / name
        if not path.exists():
            url = f"{ROOT}/models/openspliceai-mane/400nt/{name}"
            urllib.request.urlretrieve(url, path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Poids incorrects pour {name}")
        model = SpliceAI(32, np.full(8, 11), np.repeat([1, 4], 4))
        state = torch.load(path, weights_only=True, map_location="cpu")
        model.load_state_dict(state)
        yield model.eval()


def targets():
    with closing(sqlite3.connect(DATA / "mane-v1.5.sqlite")) as db:
        for record, in db.execute("SELECT payload FROM transcript"):
            model = json.loads(record)
            if model["gene"] in GENES and model["mane"] == "MANE Select":
                yield model


def reference(folder, model):
    path = folder / (model["gene"] + ".txt")
    start, end = model["start"] - 1, model["end"]
    if not path.exists():
        url = (
            "https://api.genome.ucsc.edu/getData/sequence?genome=hg38"
            f";chrom=chr{model['chrom']};start={start};end={end}"
        )
        with urllib.request.urlopen(url, timeout=60) as response:
            result = json.load(response)
        path.write_text(result["dna"].upper(), encoding="ascii")
    dna = path.read_text(encoding="ascii")
    if len(dna) != end - start or set(dna) - set("ACGT"):
        raise ValueError(f"Séquence invalide pour {model['gene']}")
    return dna


def windows(model, dna):
    reverse = model["strand"] == "-"
    padded = "N" * 250 + dna + "N" * 250
    for (_, left), (right, _) in zip(model["exon"], model["exon"][1:]):
        for anchor, step in [(left, 1), (right, -1)]:
            donor = (step == 1) != reverse
            for n in (1, 2):
                pos = anchor + step * n
                i = pos - model["start"]
                seq = padded[i:i + 501]
                for alt in seq[250] + "ACGT".replace(seq[250], ""):
                    key = f"chr{model['chrom']}:{pos}:{seq[250]}:{alt}"
                    edited = seq[:250] + alt + seq[251:]
                    yield key, edited, anchor - pos, donor


def predict(ensemble, strings, reverse):
    code = np.zeros(256, dtype=np.int64)
    code[list(b"ACGT")] = [1, 2, 3, 4]
    data = np.frombuffer("".join(strings).encode(), dtype=np.uint8)
    indices = code[data].reshape(len(strings), 501)
    encoded = np.eye(5, dtype=np.float32)[indices, 1:]
    batch = torch.from_numpy(encoded).transpose(1, 2)
    if reverse:
        batch = batch.flip((1, 2))
    with torch.inference_mode():
        scores = torch.stack([network(batch) for network in ensemble])
    return (scores.flip(-1) if reverse else scores).numpy()


def measurements(ref, alt, distance, donor):
    channel = 2 if donor else 1
    change = alt - ref
    losses = -change[:, channel, 50 + distance]
    gains = change[:, 1:, :].max(axis=(1, 2))
    mean = change.mean(axis=0)
    deltas = [mean[1].max(), -mean[1].min(), mean[2].max(), -mean[2].min()]
    return [
        round(float(x), 6) for x in (
            ref[:, channel, 50 + distance].mean(),
            alt[:, channel, 50 + distance].mean(),
            losses.min(), gains.max(), *deltas,
        )
    ]


def evaluate(ensemble, model, dna):
    rows = list(windows(model, dna))
    output = {}
    for i in range(0, len(rows), 24):
        batch = rows[i:i + 24]
        seq = [r[1] for r in batch]
        values = predict(ensemble, seq, model["strand"] == "-")
        for j, (key, _, offset, donor) in enumerate(batch):
            if j % 4:
                reference = values[:, j - j % 4]
                output[key] = measurements(
                    reference, values[:, j], offset, donor
                )
    if len(output) != (len(model["exon"]) - 1) * 12:
        raise ValueError("Nombre inattendu de substitutions")
    return dict(
        gene=model["gene"], transcript=model["transcript"],
        dna_sha256=hashlib.sha256(dna.encode()).hexdigest(), records=output,
    )


def main(folder, selected):
    torch.set_num_threads(1)
    folder.mkdir(exist_ok=True, parents=True)
    ensemble = list(models(folder))
    entries = {}
    for model in targets():
        gene = model["gene"]
        path = folder / (gene + ".json")
        if not selected or gene in selected:
            result = evaluate(ensemble, model, reference(folder, model))
            path.write_text(json.dumps(result), encoding="ascii")
            print(gene, len(result["records"]), flush=True)
        if path.exists():
            entries[gene] = json.loads(path.read_text(encoding="ascii"))
    if not selected and sorted(entries) == sorted(GENES):
        publish(entries)


def publish(entries):
    data = dict(revision=REV, genes=entries)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    (DATA / "splice-mane.json.gz").write_bytes(gzip.compress(raw, mtime=0))
    print(hashlib.sha256(raw).hexdigest())


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:])
