# Entropy concavity for four, five and six positively weighted Bernoulli summands

Zenodo: [doi:10.5281/zenodo.24517500](https://doi.org/10.5281/zenodo.24517500) (all versions).

Jörg Neunhäuserer conjectures that a family of recursively overlapped Bernoulli distributions has concave entropy. In Amir's formulation the question is whether the Shannon entropy of a sum of independent Bernoulli(p) variables with positive real weights is concave in p; Amir proves this for at most three summands. This paper proves strict concavity for four, five and six summands, which settles the conjecture through six summands.

The entropy depends on the weights only through which subset sums coincide. Every positive weight vector has an integer vector with coordinates at most floor(m^(m/2)) and the same sign, zero included, of every difference of two subset sums (the vertex and determinant argument used by Muroga, Toda and Takasu for threshold functions, applied to all comparisons of two subset sums); there are 23, 216 and 6,767 entropy profiles for four, five and six summands, and for six summands they are enumerated through the spaces of subset-sum relations (23,273 orbits). Exact rational Bernstein interval bounds prove a negative second derivative for each entropy profile away from the endpoints, and an analytic estimate covers the endpoints. For every number of summands the paper also bounds the second derivative near the endpoints and finds its leading term. Arbitrary positive weights from seven summands onward remain open.

## Contents

- `main.tex`, `main.pdf`: the article.
- `code/`: the programs and the complete proof data; `code/README.md` gives the commands and the expected outputs. Python 3.9 or later (standard library only) and a C++17 compiler suffice. The six-summand certificate is about 11 MB.
- `CREDITS.md`: what is known, what is new, and where each piece comes from.
- `SHA256SUMS`: checksums of every file in the repository.

## License

The text is released under CC BY 4.0 and the code under the MIT license; see `LICENSE`.
