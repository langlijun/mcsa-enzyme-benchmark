# Data and licensing

The [MIT license](../LICENSE) applies to the original software and documentation. Third-party data and model outputs retain their applicable terms. See the [third-party notices](../THIRD_PARTY_NOTICES.md), [AlphaFold 3 output terms](../benchmark/notices/AF3_OUTPUT_TERMS_OF_USE.md) and [accompanying notice](../benchmark/notices/Legally_Binding_Terms_of_Use.txt).

Each task supplies a protein sequence, an assembly and chemical input definition, and references for its geometric criteria. The repository includes 400 predicted structures and their model scores and ranks. The [sample manifest](../benchmark/prediction_manifest400.json) records the SHA-256 digest of each prediction and task definition. The [data manifest](../benchmark/manifest.json) covers task inputs, metadata, notices and baseline counts.

Reproducing the evaluation requires the installed Python package and the files in this repository. Generating predictions requires the corresponding model software, weights and model-specific inputs. See [data and citation](publication.md) for the connection to the 200-case dataset.
