# Model setup

[Overview](../README.md) · [Evaluation](evaluation.md)

The main environment reads FASTA, calculates descriptors and AGGRESCAN scores, runs the optional programs, validates outputs and writes reports. The external programs have different Python and PyTorch requirements. Use separate environments and point one configuration file at their executables. A model is loaded once per uncached batch and condition, not once per sequence.

## Install only the predictors you need

```bash
cp examples/models.json config.local.json
```

Edit the paths in `config.local.json`. Delete unused predictor sections. No unconfigured model is downloaded by ProtTimbre. Use absolute paths for executables and directories. Paths can contain environment variables. Use trusted programs and model snapshots. Keep the configuration, sequences and model files outside version control.

| Program | Version used to define the adapter | Installation and inputs |
| --- | --- | --- |
| [NetSolP](https://github.com/teevee112/NetSolP-1.0/tree/2b46f418d240f09e143e497b100662d90f46f124/PredictionServer) | 1.0, `2b46f41` | Use the [DTU download](https://services.healthtech.dtu.dk/services/NetSolP-1.0/) for the pretrained models. The Git repository alone lacks the ONNX weights. |
| [DeepSTABp](https://github.com/CSBiology/deepStabP/tree/87acc74a2d88745fcbedf75335922e2a02b68de1/src/Api) | `87acc74` | Use the upstream Python API directory and its checkpoint. This adapter calls the local Python implementation directly. |
| [Stoic](https://github.com/PickyBinders/stoic/tree/adb72e0ddcb755c285b92fba264661cdfaab6b83) | `adb72e0` | Install the upstream package with its own dependencies and make the [checkpoint](https://huggingface.co/PickyBinders/stoic) and ESM-2 assets available locally. |

### NetSolP

1. Extract the DTU package. Set `server` to the folder containing `predict.py` and `data.py`. Set `models` to the directory containing `ESM12_alphabet.pkl` and the quantized ONNX files.
2. In an isolated environment, install the upstream `requirements_cpu.txt` or `requirements_gpu.txt` for your platform. Set `python` to that interpreter.
3. Select `ESM1b`, `Distilled`, `ESM12` or `Both`. The last option combines two model families. The adapter independently sets `--PREDICTION_TYPE SU` to request the two endpoints in one command. Use the same model for a complete comparison cohort.
4. Activate the expression scenario with `--host ecoli`. This is the expression host, which can differ from the source organism. A score from U represents usability for purification. It has no yield unit.

### DeepSTABp

1. Set `api_dir` to `src/Api` in the specified checkout. Check that the Lightning checkpoint under `trained_model` is present.
2. Use the upstream [requirements](https://github.com/CSBiology/deepStabP/blob/87acc74a2d88745fcbedf75335922e2a02b68de1/src/Api/requirements.txt) in a separate environment. The upstream API targets Python 3.9 and older PyTorch and Lightning versions. Set `python` to the environment's interpreter. Only the Python portion is required.
3. The API loads [ProtT5-XL-UniRef50](https://huggingface.co/Rostlab/prot_t5_xl_uniref50) by identifier. Stage the model and tokenizer in the cache for offline execution. The referenced implementation embeds on CPU and can be slow. The adapter spaces residues before tokenization, following the upstream FASTA reader.
4. Set `--growth-c` in degrees Celsius for the source organism and `--mode Cell` or `--mode Lysate` for the TPP scenario. Leave them unset if unknown. If you use a common reference condition for comparison, document that assumption. TPP apparent melting points can differ from purified-protein measurements. Small predicted differences between closely related proteins need independent validation.

### Stoic

In a fresh interpreter compatible with the upstream package, install the specified revision.

```bash
python -m pip install 'git+https://github.com/PickyBinders/stoic.git@adb72e0ddcb755c285b92fba264661cdfaab6b83'
command -v stoic_predict_stoichiometry
```

Set `executable` to the resulting absolute path. Set `model` to a local checkpoint directory or the model identifier. Choose `auto`, `cpu` or `cuda` for `device`. The upstream model can fetch additional assets on first use. Cache the dependencies on a compatible machine before transferring them to offline compute nodes. After staging, use `HF_HUB_OFFLINE=1` for Hugging Face libraries.

The adapter creates one FASTA file per distinct sequence, uses full-length inference with a cap of 1,024 tokens and reads the three highest-ranked oligomeric states. Stoic would interpret multiple sequences in one input file as a single complex. Both NetSolP and this Stoic configuration skip sequences above 1,022 residues to avoid partial-sequence scores. This is an adapter limit.

## Verify each setup

```bash
prottimbre doctor --config config.local.json
prottimbre assess --fasta examples/proteins.fasta --config config.local.json \
  --metadata examples/metadata.tsv -o runs/model_check
```

The doctor checks path and file availability plus selected package metadata. It cannot validate hardware, model compatibility, checkpoint integrity, numerical accuracy or remote caches. The mixed example intentionally omits some predictions. Test `--require-all` on an applicable homogeneous cohort. Check `manifest.json` and individual status columns before interpreting scores. For CPU or GPU failures inspect the local model logs and reduce `--batch-size` if necessary.

## Cache identity

Each cache entry uses the normalized sequence digest, ProtTimbre version, predictor name and configured settings. Only DeepSTABp also includes growth temperature and TPP mode. Descriptor charge uses the requested pH. Changes to a job name or group label do not require model inference. A changed model path or version causes a cache miss. When replacing files at the same path, change the model's `version` tag or use `--refresh`. Checkpoint contents are not automatically hashed.

The SQLite file contains sequence digests and model outputs. It is intended for reuse across local runs. Use a separate output directory for concurrent jobs and local storage with reliable file locking. Large batches amortize model startup. Small batches limit the number of inputs to retry after a failed invocation.
