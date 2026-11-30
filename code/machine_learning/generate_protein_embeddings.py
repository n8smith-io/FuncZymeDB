#!/usr/bin/env python3
"""Generate mean-pooled ESMC embeddings for a protein FASTA file."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from workflow_utils import load_fasta, save_embeddings


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate FuncPred-AI ESMC embeddings.")
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", choices=("esmc_300m", "esmc_600m"), default="esmc_600m")
    parser.add_argument("--layer", type=int, help="Zero-based transformer block index. Default: model output embeddings.")
    parser.add_argument("--device", default="cpu", help="Torch device, such as cpu or cuda.")
    return parser.parse_args()


def embed_sequences(records: dict[str, str], model_name: str, device: str, layer: int | None = None) -> np.ndarray:
    import torch
    from esm.models.esmc import ESMC
    from esm.sdk.api import ESMProtein, LogitsConfig

    if layer is not None and layer < 0:
        raise ValueError("--layer must be nonnegative.")
    model = ESMC.from_pretrained(model_name, device=torch.device(device)).eval()
    config = LogitsConfig(return_embeddings=layer is None, return_hidden_states=layer is not None,
                          ith_hidden_layer=layer if layer is not None else -1)
    vectors: list[np.ndarray] = []
    for index, (sequence_id, sequence) in enumerate(records.items(), start=1):
        with torch.no_grad():
            encoded = model.encode(ESMProtein(sequence=sequence))
            output = model.logits(encoded, config)
        if layer is not None and output.hidden_states.shape[0] != 1:
            raise ValueError(f"Layer {layer} is outside {model_name}.")
        tensor = output.embeddings[0] if layer is None else output.hidden_states[0, 0]
        if not sequence or tensor.shape[0] != len(sequence) + 2:
            raise ValueError(f"Unexpected residue/token count for {sequence_id!r}.")
        residues = tensor[1:-1].detach().float().cpu()
        vectors.append(residues.mean(dim=0).numpy())
        print(f"embedded {index}/{len(records)}: {sequence_id}")
    return np.vstack(vectors) if vectors else np.empty((0, 0), dtype=np.float32)


def main() -> None:
    args = parse_args()
    records = load_fasta(args.fasta)
    if not records:
        raise SystemExit("The input FASTA contains no sequences.")
    matrix = embed_sequences(records, args.model, args.device, args.layer)
    feature = args.model if args.layer is None else f"{args.model}:layer={args.layer}"
    save_embeddings(args.output, list(records), matrix, feature)


if __name__ == "__main__":
    main()
