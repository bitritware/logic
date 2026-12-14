# Chai

Chai is a signed three-valued algebra research project on the domain

\[
D = \{-1,0,+1\}.
\]

This directory is the long-term project entry point. It contains project-level documentation and keeps each conference, publication, or research release in its own subdirectory. The purpose is to preserve a stable record of each research package while allowing Chai to develop through later papers and extensions.

## Current publication archive

### ISMVL 2027

The [`ISMVL2027/`](ISMVL2027/README.md) directory contains the versioned manuscript package prepared for the 2027 IEEE International Symposium on Multiple-Valued Logic.

It keeps the manuscript, supplementary material, source files, verification programs, result data, and run records together. Treat this directory as the archive for the ISMVL 2027 version; later revisions or other Chai activities should be recorded separately rather than silently replacing this snapshot.

- [ISMVL 2027 archive and instructions](ISMVL2027/README.md)
- [Main manuscript PDF](ISMVL2027/paper/chai_ismvl2027_v1.pdf)
- [Supplementary material PDF](ISMVL2027/paper/chai_ismvl2027_v1_supplement.pdf)
- [LaTeX manuscript source](ISMVL2027/paper/chai_ismvl2027_v1.tex)
- [Verification package](ISMVL2027/verification/)

## Algebra overview

Chai starts from Boolean negation, \(\mathsf{not}(b)=1-b\), and parameterizes its constant to obtain the signed difference operation

\[
\operatorname{DIF}(a,b)=\sigma(a-b),
\qquad
\sigma(x)=
\begin{cases}
+1 & x>0,\\
0 & x=0,\\
-1 & x<0.
\end{cases}
\]

The zero-section gives

\[
\operatorname{ANT}(b)=\operatorname{DIF}(0,b)=-b,
\]

which extends the Boolean carrier \(B=\{0,1\}\) to \(D=\{-1,0,+1\}\).

The seven primitives are SYN, DIF, OR, XOR, AND, NOT, and ANT. The ISMVL 2027 paper studies their algebraic relationships, the generation of zero-fixing, odd, and Boolean-preserving operations, and the functional completeness of all 127 nonempty subsets of the signature.

## Project organization

```
chai/
├── README.md
├── CITATION.cff
├── LICENSE
└── ISMVL2027/
    ├── README.md
    ├── paper/
    │   ├── chai_ismvl2027_v1.pdf
    │   ├── chai_ismvl2027_v1.tex
    │   ├── chai_ismvl2027_v1_supplement.pdf
    │   └── chai_ismvl2027_v1_supplement.tex
    └── verification/
        ├── source code and scripts
        ├── classification and term catalogues
        ├── machine-readable results and logs
        └── SHA256SUMS
```

Future Chai publications or research tracks can be added as sibling directories, for example `ISMVL2028/` or `Research/`, each with its own README and versioned materials.

## Citation

The project-level citation metadata is maintained in [`CITATION.cff`](CITATION.cff). When citing a specific result, identify the corresponding paper and version in its archive. When a versioned Zenodo record or DOI is available, cite that archived release for reproducibility.

## License and publication rights

The Apache License 2.0 text in [`LICENSE`](LICENSE) applies only to the original software and verification source files in this project that are identified as being licensed under Apache-2.0. It does **not** license the ISMVL 2027 manuscript, its supplementary publication material, or third-party materials. Those materials remain subject to their own copyright notices, publisher terms, and any applicable publication agreement.

The license statement is not a representation that IEEE copyright has been transferred or that any particular IEEE publication agreement has been signed. Before reusing manuscript or supplementary material, check the applicable rights and notices for the specific file. If a file has no clear license notice, do not assume that the Apache license applies to it.
