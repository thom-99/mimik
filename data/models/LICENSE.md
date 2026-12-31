# Licence of the models

The [MIT licence](../../LICENSE) of this project covers its code. **It does not cover the Oxford Nanopore model in this folder.** Models are treated here as bound to the terms of the reads they learned from.

| Model | Terms | Credit |
|---|---|---|
| `ont-r10-sup` | **[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/): not for commercial use** | Oxford Nanopore Technologies, [Open Data](https://registry.opendata.aws/ont-open-data/), set giab_2025.01 |
| `revio-hifi`, `novaseq-6000`, `sequel2-hifi-20kb` | Terms of the public sources apply | Genome in a Bottle Consortium, NIST. For `novaseq-6000` also Google, brain-genomics-public |
| All others | Terms of the public sources apply | The laboratories that released the runs |

Changes made to the Oxford Nanopore data: Mimik was trained on a part of the reads. The models hold learned numbers and no reads. `ont-r10-sup` also learned from public runs of other laboratories.

`mimik models --info NAME` and [benchmark/models.json](../../benchmark/records/models.json) name the reads behind each model. The public archives set no licence of their own for these runs, so ask the source if your use needs certainty.
