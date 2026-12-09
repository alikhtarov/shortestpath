# Provenance and project status

The repository packages the line-arrangement investigation through October 9, 2026, with project scaffolding prepared on October 10. It was developed through an AI-assisted research conversation directed by the repository owner.

The manuscript is a proposed result. It has not been independently human-reviewed, formally verified, or established as novel. Its exact-real computational model and its numerical prototype must be distinguished.

Six fresh AI tasks reviewed generic geometry, secant geometry, complexity, literature, sparse implementation, and symbolic limits. They were given the manuscript and scoped assignments without the discovery history. They used the same model family. “Independent” in those reports describes task separation or separately written constructions, not human review or cross-model validation.

## Packaging changes

- Current PDFs and canonical LaTeX sources are collected in `paper/`.
- The numerical prototype is packaged under `src/shortestpath/`; its old research entry point delegates to it.
- LaTeX compatibility entry points preserve older build commands.
- Fresh verification runs are isolated so they do not overwrite committed evidence.
- Documentation, CLI smoke tests, regression tests, a Makefile, and a GitHub Actions workflow were added.
- Workspace-specific prefixes were removed from reviewer report paths.

The numerical geometry and exact checker algorithms were not changed during packaging. The source manuscript changed only its appendix include path. Checked-in PDFs preserve the prior working snapshot. Rebuilt PDFs may differ in metadata or TeX rendering.

Exploratory scripts, failed conjectures, intermediate counterexamples, progress checkpoints, and the earlier restricted-case offset solver were removed from this tree. Reviewer reports may still mention those files by name. Third-party papers downloaded during the literature audit are not redistributed here; the literature report links to the sources.

Code and data are under the MIT License (`LICENSE`); the manuscript, documentation, and written reports are under CC BY 4.0 (`LICENSE-docs`). The package metadata does not assign manuscript authorship or claim a peer-reviewed publication.
