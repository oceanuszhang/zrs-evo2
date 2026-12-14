"""Modal app: score DNA sequences with Evo 2 (7B) log-likelihoods.

    modal run modal_app.py::download_weights   # once, CPU only: cache weights in a Volume
    modal run modal_app.py                      # score data/sequences/*.fasta on an A100

The local entrypoint writes results/evo2_raw_scores.json; score.py turns that into
the CSV. Evo 2 7B runs in bf16 without Transformer Engine (only the 1B/20B/40B
checkpoints need FP8 on Hopper), so a single A100-40GB is enough.
"""

import json
from pathlib import Path

import modal

MODEL_NAME = "evo2_7b"                    # HF repo arcinstitute/evo2_7b (public, not gated)
HF_REPO = f"arcinstitute/{MODEL_NAME}"
CACHE = "/cache"
FLASH_ATTN_WHEEL = (
    "https://github.com/Dao-AILab/flash-attention/releases/download/v2.8.0.post2/"
    "flash_attn-2.8.0.post2+cu12torch2.7cxx11abiTRUE-cp311-cp311-linux_x86_64.whl"
)

image = (
    modal.Image.debian_slim(python_version="3.11")
    # torch from PyPI ships its own CUDA 12.6 runtime; the prebuilt flash-attn wheel
    # matches torch 2.7 / cxx11 ABI, so nothing is compiled in the image.
    .pip_install("torch==2.7.1")
    .pip_install(FLASH_ATTN_WHEEL, "evo2==0.6.0", "vtx==1.1.0")
    .env({"HF_HOME": f"{CACHE}/hf"})
)

weights = modal.Volume.from_name("evo2-weights", create_if_missing=True)
app = modal.App("zrs-evo2", image=image)


@app.function(volumes={CACHE: weights}, timeout=60 * 60, cpu=2, memory=4096)
def download_weights():
    """Fetch the checkpoint into the Volume without holding a GPU."""
    from huggingface_hub import snapshot_download

    path = snapshot_download(HF_REPO)
    weights.commit()
    print(f"cached {HF_REPO} at {path}")


@app.cls(gpu="A100-40GB", volumes={CACHE: weights}, memory=40 * 1024, timeout=30 * 60,
         scaledown_window=60)
class Evo2Scorer:
    @modal.enter()
    def load(self):
        from evo2 import Evo2

        self.model = Evo2(MODEL_NAME)

    def _token_logprobs(self, seq):
        """log p(x_i | x_<i) for i = 1..L-1 (the first base has no context)."""
        import torch

        ids = torch.tensor(self.model.tokenizer.tokenize(seq), dtype=torch.long,
                           device="cuda:0").unsqueeze(0)
        with torch.inference_mode():
            logits, _ = self.model.model(ids)  # StripedHyena -> (logits, inference_params)
        logprobs = torch.log_softmax(logits.float(), dim=-1)[0, :-1]
        return logprobs.gather(1, ids[0, 1:, None]).squeeze(1).cpu().tolist()

    @modal.method()
    def score(self, items, both_strands=True):
        """Score (label, sequence) pairs.

        Returns one dict per sequence with
          mean_log_likelihood  mean per-token log-likelihood (nats); the average of
                               the two strand means when both_strands is True
          mean_ll_fwd / _rc    per-strand means
          per_token_fwd / _rc  per-position scores in forward coordinates (length L);
                               None where a strand has no prediction (first base for
                               fwd, last base for rc)
        """
        comp = str.maketrans("ACGTN", "TGCAN")
        out = []
        for label, seq in items:
            seq = seq.upper()
            fwd = [None] + self._token_logprobs(seq)
            res = dict(label=label, length=len(seq), per_token_fwd=fwd,
                       mean_ll_fwd=sum(fwd[1:]) / (len(seq) - 1))
            if both_strands:
                rc = self._token_logprobs(seq.translate(comp)[::-1])
                res["per_token_rc"] = rc[::-1] + [None]  # rc[k] predicts fwd position L-2-k
                res["mean_ll_rc"] = sum(rc) / len(rc)
                res["mean_log_likelihood"] = (res["mean_ll_fwd"] + res["mean_ll_rc"]) / 2
            else:
                res["mean_log_likelihood"] = res["mean_ll_fwd"]
            out.append(res)
            print(f"{label}: L={len(seq)} mean_ll={res['mean_log_likelihood']:.4f}")
        return out


def read_fastas(directory):
    """Single-record FASTAs labelled by file stem (e.g. python_bivittatus_ext).

    Minimal reader so the local entrypoint needs nothing beyond modal."""
    return [(path.stem, "".join(l.strip() for l in path.read_text().splitlines()
                                if not l.startswith(">")))
            for path in sorted(Path(directory).glob("*.fasta"))]


@app.local_entrypoint()
def main(seq_dir: str = "data/sequences", out: str = "results/evo2_raw_scores.json"):
    items = read_fastas(seq_dir)
    print(f"scoring {len(items)} sequences with {MODEL_NAME}")
    results = Evo2Scorer().score.remote(items)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text(json.dumps(dict(model=MODEL_NAME, results=results)))
    print(f"wrote {out}")
