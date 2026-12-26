"""Offline ORACLE-Sol and PLM_Sol inference in an independent PyTorch environment."""

import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def records(path, name):
    lines = path.read_text(encoding="ascii").splitlines()
    if not lines or len(lines) % 2:
        raise ValueError("Expected one SHA256 header and one sequence line per record")
    seen = set()
    data = []
    for header, seq in zip(lines[::2], lines[1::2], strict=True):
        key = hashlib.sha256(seq.encode("ascii")).hexdigest()
        if header != ">" + key or key in seen:
            raise ValueError(f"Invalid or duplicate FASTA identifier at record {len(data) + 1}")
        if not seq or not set(seq) <= AA:
            raise ValueError(f"Invalid protein sequence: {key}")
        if (name == "plm" and len(seq) < 9) or (name == "oracle" and len(seq) > 1022):
            raise ValueError(f"Unsupported {name} sequence length: {len(seq)}")
        seen.add(key)
        data.append((key, seq))
    return data


def state(p):
    import torch

    return torch.load(p, map_location="cpu", weights_only=True)


def plm(source, base, device):
    import torch
    from biLSTM_TextCNN import biLSTM_TextCNN
    from transformers import T5EncoderModel

    vocab = json.loads((base / "tokens.json").read_text())
    if vocab != {aa: i for i, aa in enumerate("ALGVSREDTIPKFQNYMHWC", 3)}:
        raise ValueError("Invalid ProtT5 token vocabulary")
    head = biLSTM_TextCNN()
    head.load_state_dict(state(base / "plm/model_param.t7"), strict=True)
    head.to(device).eval()
    model, info = T5EncoderModel.from_pretrained(
        str(source), local_files_only=True, torch_dtype=torch.float16, output_loading_info=True
    )
    if any(info[k] for k in ("missing_keys", "unexpected_keys", "mismatched_keys", "error_msgs")):
        raise ValueError(f"Incomplete ProtT5 checkpoint: {info}")
    model.to(device).eval()

    def predict(seqs):
        data = [[vocab[x] for x in s] + [1] for s in seqs]
        length = max(map(len, data))
        inp = torch.tensor([x + [0] * (length - len(x)) for x in data], device=device)
        enc = model(input_ids=inp, attention_mask=inp.ne(0).long()).last_hidden_state
        if enc.dtype != torch.float16 or enc.shape != (*inp.shape, 1024):
            raise ValueError("Expected ProtT5 FP16 embeddings with width 1024")
        pred = []
        for e, s in zip(enc, seqs, strict=True):
            x = e[: len(s)].float().T.contiguous().unsqueeze(0)
            mask = torch.ones((1, len(s)), dtype=torch.bool, device=device)
            pred.append(head(x, mask).flatten())
        return torch.cat(pred).cpu().tolist()

    return predict


def oracle(source, base, device):
    import esm
    import torch
    from predictor import SolubilityMLP
    from transformers import EsmConfig, EsmModel

    head = SolubilityMLP()
    head.load_state_dict(state(base / "oracle/mlp_head.pt"), strict=True)
    head.to(device).eval()
    with torch.serialization.safe_globals([argparse.Namespace]):
        raw = state(source)
    core, abc = esm.pretrained.load_model_and_alphabet_core("esm2_t33_650M_UR50D", raw)
    del raw
    if (core.num_layers, core.embed_dim, core.attention_heads) != (33, 1280, 20):
        raise ValueError("Expected ESM2-650M")
    converter = abc.get_batch_converter()
    # Convert the locally cached official Meta ESM2 encoder to the Transformers implementation.
    model = EsmModel(
        EsmConfig.from_json_file(str(base / "esmconfig.json")), add_pooling_layer=False
    )

    def copy(to, src):
        to.load_state_dict(src.state_dict(), strict=True)

    copy(model.embeddings.word_embeddings, core.embed_tokens)
    copy(model.encoder.emb_layer_norm_after, core.emb_layer_norm_after)
    for a, b in zip(model.encoder.layer, core.layers, strict=True):
        copy(a.attention.self.query, b.self_attn.q_proj)
        copy(a.attention.self.key, b.self_attn.k_proj)
        copy(a.attention.self.value, b.self_attn.v_proj)
        copy(a.attention.output.dense, b.self_attn.out_proj)
        copy(a.attention.LayerNorm, b.self_attn_layer_norm)
        copy(a.intermediate.dense, b.fc1)
        copy(a.output.dense, b.fc2)
        copy(a.LayerNorm, b.final_layer_norm)
    model.eval().to(device)
    core.eval().to(device)

    def tokens(seqs):
        x = converter([(str(i), s) for i, s in enumerate(seqs)])[2].to(device)
        return x, x.ne(abc.padding_idx).long()

    # Verify parity between two distinct implementations, including padding.
    test, mask = tokens(["ACDEFGHIKLMNPQRSTVWY" * 3, "YVTSRQPNMLKIHGFEDCA"])
    ref = core(test, repr_layers=[33])["representations"][33][:, 0, :]
    alt = model(input_ids=test, attention_mask=mask).last_hidden_state[:, 0, :]
    torch.testing.assert_close(ref, alt, rtol=0.002, atol=0.0002)
    del core

    def predict(seqs):
        x, mask = tokens(seqs)
        if x.shape[1] != max(map(len, seqs)) + 2:
            raise ValueError("Unexpected ESM2 token count")
        cls = model(input_ids=x, attention_mask=mask).last_hidden_state[:, 0, :]
        return torch.softmax(head(cls), dim=-1)[:, 1].cpu().tolist()

    return predict


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=("oracle", "plm"))
    for arg in ("assets", "backbone", "fasta", "output"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), required=True)
    args = parser.parse_args()
    data = records(args.fasta, args.model)
    base = args.assets.resolve(strict=True)
    source = args.backbone.resolve(strict=True)
    head_file = "predictor.py" if args.model == "oracle" else "biLSTM_TextCNN.py"
    if not (base / args.model / head_file).is_file():
        raise FileNotFoundError(base / args.model / head_file)
    if args.model == "plm" and not source.is_dir():
        raise ValueError("Expected a local ProtT5 checkpoint directory")
    os.environ.update(TRANSFORMERS_OFFLINE="1", HF_HUB_OFFLINE="1", HF_HUB_DISABLE_TELEMETRY="1")
    sys.path[:0] = [str(base / args.model), str(base / "vendor/lib")]
    import torch

    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA requested but unavailable")
    torch.manual_seed(2026)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    rows = ["id\tscore\n"]
    with torch.inference_mode():
        load = oracle if args.model == "oracle" else plm
        predict = load(source, base, torch.device(args.device))
        i = 0
        while i < len(data):
            batch = []
            longest = 0
            for key, seq in data[i : i + 24]:
                if batch and (len(batch) + 1) * (max(longest, len(seq)) + 2) > 4600:
                    break
                longest = max(longest, len(seq))
                batch.append((key, seq))
            scores = predict([seq for _, seq in batch])
            for (key, _), v in zip(batch, scores, strict=True):
                if not math.isfinite(v) or not 0 <= v <= 1:
                    raise ValueError(f"Invalid {args.model} score for {key}")
                rows.append(f"{key}\t{v}\n")
            i += len(batch)
    with args.output.open("x", encoding="ascii") as f:
        f.writelines(rows)


if __name__ == "__main__":
    main()
