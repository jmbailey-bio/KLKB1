# Kallikrein and bradykinin B2 blockade in hereditary angioedema

Passed internal AI review (2026-12-07).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24925577.svg)](https://doi.org/10.5281/zenodo.24925577)
[![Source and artifact checks](https://github.com/jmbailey-bio/KLKB1/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/KLKB1/actions/workflows/verify.yml)

This preprint compares published hereditary angioedema trial endpoints with three separate public-data analyses: plasma-exosome miRNA in GSE270837, 2026 spontaneous reports for six US products, and ligand burial in 2026 kallikrein and bradykinin B2 receptor structures. The six KLKB1-OPT compounds are computational substitutions, not tested inhibitors.

[Read the manuscript](KLKB1_Translational_Pharmacology_Preprint.pdf) or [inspect its Markdown source](KLKB1_Translational_Pharmacology_Preprint.md). Archived on Zenodo: [10.5281/zenodo.24925577](https://doi.org/10.5281/zenodo.24925577). Code archive: [jmbailey-bio/KLKB1](https://github.com/jmbailey-bio/KLKB1).

## Reproduce the analyses

From this directory, use Python 3.12, uv, curl and a local installation of Chrome or Chromium. The analysis scripts cache public source responses under `.cache/`. A later download can reflect database revisions. Figures read the CSV tables directly. Set `CHROME_BIN` if Chrome is not on the default path.

```sh
uv run --python 3.12 clinical_sources.py
uv run --python 3.12 geo_klkb1_genomics_audit.py
uv run --python 3.12 faers_klkb1_analysis.py --self-test
uv run --python 3.12 faers_klkb1_analysis.py
uv run --python 3.12 pdb_klkb1_structure_sasa.py
uv run --python 3.12 validate_klkb1_activators_rdkit.py
uv run --python 3.12 make_klkb1_figures.py
uv run --python 3.12 build_pdf.py
```

Dependencies are declared in `pyproject.toml` (`uv.lock` is gitignored). `primary.py` is the shared download helper imported by the analysis scripts. `faers_klkb1_analysis.py --self-test` exercises the offline OpenFDA client.

## Analysis tables

| Files | Contents |
| --- | --- |
| [Literature](klkb1_primary_literature.csv) | PubMed identifiers, DOIs and issue dates for 24 screened clinical and structural papers (13 of them among the preprint's 18 references) |
| [Genetics](klkb1_genetic_variants.csv) · [Samples](geo_klkb1_samples.csv) · [Expression](geo_klkb1_audit_results.csv) | Open Targets scores, sequence-checked ClinVar alleles, donor metadata and miRNA contrasts |
| [Reports](faers_klkb1_results.csv) · [Co-reports](faers_klkb1_ddi.csv) · [Labels](faers_klkb1_label_audit.csv) | Counts, reporting odds, co-medication and the label text returned by the API |
| [Sites](klkb1_pdb_sasa_summary.csv) · [Atoms and rays](klkb1_pdb_atom_sasa.csv) · [Contacts](klkb1_pdb_pocket_residues.csv) | Biological assembly 1, pocket bins and parent-vector geometry |
| [Compounds](klkb1_inhibitor_candidates.csv) | Canonical SMILES, descriptors, stereochemistry and the pH 7.4 charge scenario |

Blank inference cells indicate an unestimable contrast. FDA report counts describe submitted cases and do not estimate clinical incidence. Filter the atom table to `record=atom` before summing areas. Rows marked `ray` are parent C–H geometry checks. Auxiliary sensitivity checks noted in the manuscript (concomitant-only arm shares, suspect-role FAERS re-estimates, Drugs@FDA pellet NDA219776, and 960-point SASA discretization) were audited directly against live and cached source records outside the main table-export scripts.

Jacob M. Bailey · Independent Researcher · ORCID 0009-0000-6433-5772
