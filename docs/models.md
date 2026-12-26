# Model setup

[Overview](../README.md) · [Evaluation](evaluation.md)

The main environment reads FASTA, calculates descriptors and AGGRESCAN scores, runs the optional programs, validates outputs and writes reports. The external programs have different Python and PyTorch requirements. Use separate environments and point one configuration file at their executables. A model is loaded once per uncached batch and condition, not once per sequence.

## Install only the predictors you need

```bash
cp examples/models.json config.local.json
```

Edit `config.local.json` and delete unused predictor sections. Executables and directories starting with `./` or `../` are relative to the configuration file, regardless of where you run ProtTimbre. The example assumes a `models` directory beside the copied configuration. Absolute paths, `~` and environment variables also work. Stoic checkpoint identifiers follow the separate rules below. Use only trusted programs and model snapshots. Keep local configuration, sequences and model files outside version control.

| Program | Version used to define the adapter | Installation and inputs |
| --- | --- | --- |
| [NetSolP](https://github.com/teevee112/NetSolP-1.0/tree/2b46f418d240f09e143e497b100662d90f46f124/PredictionServer) | 1.0, `2b46f41` | Use the [DTU download](https://services.healthtech.dtu.dk/services/NetSolP-1.0/) for the pretrained models. The Git repository alone lacks the ONNX weights. |
| [DeepSTABp](https://github.com/CSBiology/deepStabP/tree/87acc74a2d88745fcbedf75335922e2a02b68de1/src/Api) | `87acc74` | Use the upstream Python API directory and its checkpoint. This adapter calls the local Python implementation directly. |
| [Stoic](https://github.com/PickyBinders/stoic/tree/adb72e0ddcb755c285b92fba264661cdfaab6b83) | `adb72e0` | Install the upstream package with its own dependencies and make the [checkpoint](https://huggingface.co/PickyBinders/stoic) and ESM-2 assets available locally. |

### NetSolP

1. Extract the DTU package. Set `server` to the folder containing `predict.py` and `data.py`. Set `models` to the directory containing `ESM12_alphabet.pkl` and the quantized ONNX files.
2. In an isolated environment, install the upstream `requirements_cpu.txt` or `requirements_gpu.txt` for your platform. Set `python` to that interpreter. The alphabet file requires the `esm` module from `fair-esm`.
3. Select `ESM1b`, `Distilled`, `ESM12` or `Both`. The last option combines two model families. The adapter independently sets `--PREDICTION_TYPE SU` to request the two endpoints in one command. Use the same model for a complete comparison cohort.
4. Activate the expression scenario with `--host ecoli`. This is the expression host, which can differ from the source organism. A score from U represents usability for purification. It has no yield unit.

### DeepSTABp

1. Set `api_dir` to `src/Api` in the specified checkout. Check that the Lightning checkpoint under `trained_model` is present.
2. Use the upstream [requirements](https://github.com/CSBiology/deepStabP/blob/87acc74a2d88745fcbedf75335922e2a02b68de1/src/Api/requirements.txt) in a separate environment. The upstream API targets Python 3.9 and older PyTorch and Lightning versions. Set `python` to the environment's interpreter. Only the Python portion is required. The upstream Lightning 1.7.7 wheel has legacy dependency metadata that pip 24.1 and later may reject. Use a compatible installer such as pip 24.0 inside that isolated environment. Keep the main ProtTimbre environment separate.
3. The API loads [ProtT5-XL-UniRef50](https://huggingface.co/Rostlab/prot_t5_xl_uniref50) by identifier. Stage the model and tokenizer in the cache for offline execution. The referenced implementation embeds on CPU and can be slow. The adapter spaces residues before tokenization, following the upstream FASTA reader.
4. Set `--growth-c` in degrees Celsius for the source organism and `--mode Cell` or `--mode Lysate` for the TPP scenario. Leave them unset if unknown. If you use a common reference condition for comparison, document that assumption. TPP apparent melting points can differ from purified-protein measurements. Small predicted differences between closely related proteins need independent validation.

### Stoic

In a fresh interpreter compatible with the upstream package, install the specified revision.

```bash
python -m pip install 'git+https://github.com/PickyBinders/stoic.git@adb72e0ddcb755c285b92fba264661cdfaab6b83'
command -v stoic_predict_stoichiometry
```

Set `executable` to the resulting absolute path. Set `model` to an absolute local checkpoint directory or a Hub model identifier. Local paths support `~` and environment variables. Choose `auto`, `cpu` or `cuda` for `device`. The upstream model can fetch additional assets on first use. Cache the dependencies on a compatible machine before transferring them to offline compute nodes. After staging, use `HF_HUB_OFFLINE=1` for Hugging Face libraries.

For an offline run, check both the Stoic checkpoint and its ESM-2 dependency. Use a locally staged copy of the exact upstream snapshot and check its file hashes.

The adapter creates one FASTA file per distinct sequence, uses full-length inference with a cap of 1,024 tokens and reads the three highest-ranked oligomeric states. Stoic would interpret multiple sequences in one input file as a single complex. Both NetSolP and this Stoic configuration skip sequences above 1,022 residues to avoid partial-sequence scores. This is an adapter limit.

## Verify each setup

Start with a static check of the configured executables, files and selected Python dependencies. This does not load weights. Add `--require-all` if all five prediction endpoints must be configured.

```bash
prottimbre doctor --config config.local.json
```

Once model assets are available, run a live integration check. External tools may access their own model hubs unless configured for offline use. Supply a new or empty directory.

```bash
prottimbre doctor --config config.local.json --require-all --smoke-test runs/model_check
prottimbre verify runs/model_check --require-all
```

The smoke test writes two artificial sequences, forces fresh inference and checks that the configured endpoints each produce two valid records. The test metadata uses soluble proteins, an *E. coli* host and a 37 °C source in lysate mode to exercise the conditional interfaces. These settings apply only to the test. A full run should report 10/10 predictions and 2/2 complete rows. Omit `--require-all` when intentionally testing a subset. With no configuration file, `prottimbre doctor --smoke-test runs/cpu_check` exercises the default CPU installation.

A failed preflight stops before inference. A failed model invocation leaves the available reports and per-tool logs in the output directory. Check that each configured interpreter imports its own packages and that model assets are accessible in that environment. For a rerun, choose a new output directory to preserve diagnostics.

### Reading model output

NetSolP must return unique column names, the original sequence for each identifier and both scores. DeepSTABp must return a list of named predictions. Stoic results are ordered by their reported single-chain ranks. Conflicting ranks, repeated states, malformed rows or nonfinite values fail the affected batch. The manifest records failures separately from ineligible inputs. The smoke test cannot establish predictive accuracy.

## Cache identity

Each cache entry uses the normalized sequence digest, ProtTimbre version, predictor name and configured settings. Only DeepSTABp also includes growth temperature and TPP mode. Descriptor charge uses the requested pH. Changes to a job name or group label do not require model inference. A changed model path or version causes a cache miss. When replacing weights at the same path, change the model's `version` tag to invalidate all earlier predictions. Checkpoint contents are not automatically hashed.

Use `--refresh` for a targeted rerun. Each batch invalidates its previous entries immediately before inference. A failed or interrupted refresh leaves the attempted entries absent, so a subsequent run retries them. This applies to surface entries as well. Other sequences, conditions and batches that were never attempted retain their entries. Avoid concurrent refreshes of the same keys.

The SQLite file contains sequence digests and model outputs. It is intended for reuse across local runs. Use a separate output directory for concurrent jobs and local storage with reliable file locking. Large batches amortize model startup. Small batches limit the number of inputs to retry after a failed invocation.
