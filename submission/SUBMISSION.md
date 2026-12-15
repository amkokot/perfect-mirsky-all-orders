# Hexagon deposit preparation

## Manuscript

Title — Perfect–Mirsky holds for every order N ≠ 5

The PDF and pdfLaTeX source are in the manuscript directory. Replace the two placeholder names in the author command. Add or remove names as needed. The manuscript has no institutional affiliations. Replace the contact-email placeholder in the second author's footnote.

The source archive is [hexagon-source.zip](hexagon-source.zip). It contains main.tex and figures/perfect-mirsky-geometry.pdf.

## Contributor-supplied fields

- Enter the human contributor names and their ORCID iDs.
- Choose the distribution license in the Hexagon form.
- Complete the AI-use and human-understanding questions from the contributors' own assessment.
- Replace the placeholder author names, recompile, and rebuild the source archive before depositing.

AI systems assisted the research and manuscript preparation. The manuscript includes this description and a note that the exposition is being developed into a complete draft while the proofs are being simplified.

## Repository

Public companion — https://github.com/amkokot/perfect-mirsky-all-orders

The manuscript links to the repository on its first page and in the finite-source appendix. Individual proof references use the fixed release tag submission-draft-v1.

## Packaging

From the repository root, rebuild the archive after editing the author line.

    python3 tools/package_submission.py

Then upload the resulting ZIP through Hexagon's ORCID-authenticated submission page.

Hexagon accepts pdfLaTeX sources. Its ZIP limit is 100 MiB, and the archive plus expanded files must fit within 250 MiB. Code is hosted in this companion repository. Deposited versions receive permanent records, and a withdrawal preserves the public metadata and history. These details were checked against [Hexagon's instructions](https://hexagonmath.org/about).
