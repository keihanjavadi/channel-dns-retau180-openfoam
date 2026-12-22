# Kaggle fallback

This version targets the original fixed-step workflow, not the adaptive server-v2 case. In Kaggle select CPU (no accelerator). Attach the external `of14_bundle.tar.gz`, `channel_case.tar.gz` and `run_session.sh` as notebook inputs. The notebook searches Kaggle inputs for the script and the runner unpacks the case as `channel/`. The archive needs the original precomputed `0/U` (about 63 MB, not checked in). `case-template/` provides the other source inputs and a Kaggle-specific validation script. Add the upstream profiles to `tools/reference/` before archiving. The original archive and OpenFOAM bundle are not supplied in this repository.

For subsequent sessions, attach the latest output from the previous run so the driver can find `state_info.txt` and `channel_state.tar`. Inspect `session_log.txt` and `results/` after each session. The configured end time is 800 with averaging from 300 (units h/Uᵦ); these settings are not evidence of transition or convergence.
