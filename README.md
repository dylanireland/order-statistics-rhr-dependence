# Order statistics that draw apart are less dependent in the reversed hazard rate order

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

In 2008 S. Kochar and M. Xu conjectured that a theorem on the dependence between the ranked values of a sample
holds in a stronger sense [1]. The paper in this repository, [paper.tex](paper.tex), proves the conjecture.

The paper is on Hexagon: [hexagon:2612.11873](https://hexagonmath.org/2612.11873).

## The question

Start n equal machines at the same moment and write down when they break: the first one, the second one, and so on
up to the last one. If the first breakdown comes late, the second one will probably come late too. About the last
breakdown the first one tells much less. So the i-th and the j-th breakdown should depend less on each other when i
and j are further apart.

To see how much one breakdown tells about another one, compare two situations. In the first one the first of three
breakdowns comes early (only in one of nine cases it comes even earlier). In the second one it comes late (only in one
of nine cases it comes even later). Take a time that the second breakdown, or the last one, does not exceed with a certain
probability in the first situation. What is the probability in the second situation?

| First breakdown early | Second breakdown, first one late | Last breakdown, first one late | Quotient |
| --- | --- | --- | --- |
| 0.64 | 0 | 0.36 | 0 |
| 0.81 | 0.24 | 0.64 | 0.375 |
| 0.9025 | 0.61 | 0.81 | 0.753 |
| 0.9604 | 0.8416 | 0.9216 | 0.913 |

Without any dependence the numbers would not change. They fall much more for the second breakdown than for the last
one. The table is the same for all machines, whatever the distribution of their lifetimes is, as long as it is
continuous.

In 2005 J. Averous, C. Genest and S. Kochar proved that this comparison always goes in this direction, for all ranks
that draw apart and also for samples of different sizes under simple conditions [2]. The conjecture of 2008 asks for
more: the quotient in the last column has to grow from line to line. This means that the comparison also holds if we
only look at the cases in which the later breakdown has happened before a certain time.

## The answer

The conjecture is true for all ranks and sample sizes that satisfy the conditions of 2005. The paper has two more
results of this kind:

- If one asks how the earlier breakdown depends on the later one, a similar statement is true, with a different
  quotient (for hazard rates instead of reversed hazard rates). An example with three machines shows that the two
  quotients cannot be exchanged.
- The authors of the conjecture named another statement from which it would follow. That statement is false in
  general, so a different proof was needed.

## The idea of the proof

It is enough to look at machines without aging, whose lifetimes have an exponential distribution. Then the time
between two breakdowns is a sum of independent exponential variables, and pairs of ranks that are further apart have
more terms in their sums. The proof adds one term at a time and lets it grow slowly from 0 to its full size. At every
moment one has to know that a certain function of one variable goes down. This follows from three functions, each of
which drives the next one by a simple differential equation.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be CONFIRMED.
The program works from the definition. It takes all samples of at most 7 elements and tests the two theorems for all
pairs of ranks that satisfy the conditions, for a list of probabilities. It calculates with whole numbers and with an
upper and a lower bound for every quantity, so there are no rounding errors. It also shows that the inequality fails
when one of the conditions is dropped.

    python3 second_check.py

This takes less than a minute. It shares no code with the first program, uses random ranks and probabilities for
samples of up to 12 elements, and tests every step of the proof. At the end it checks two numerical statements that belong to
the open questions in the paper.

The programs only cover examples. That the statement holds in general rests on the proof, which does not use them.

## Earlier work

- J. W. Tukey, and later S. H. Kim and H. A. David, compared the covariances of ranked values.
- J. Averous, C. Genest and S. Kochar [2] proved the comparison of dependence that is strengthened here.
- S. Kochar and M. Xu [1] introduced the stronger comparison, proved it for ranks i and i+1 against any pair that is further
  apart, and for two pairs that both contain the last breakdown, and conjectured the general case. They also proved it for
  record values.
- B.-E. Khaledi and S. Kochar [3] extended the theorem of 2005 to generalized order statistics.
- I. Arab, M. Hadjikyriakou and P. E. Oliveira [4] gave in 2019 a general test which shows that two distributions cannot
  be compared in the convex transform order. It already covers a part of the cases in which the other statement named by Kochar and Xu
  is false, among them the smallest one.
- S. Kochar and F. L. Spizzichino [5] proved that the second value depends more on the first one when the sample is larger. The
  paper has this for any two ranks, in the sense of the comparison of 2005.

How the work was made is stated in the Acknowledgments of the paper.

1. S. Kochar and M. Xu, [A new dependence ordering with applications](https://doi.org/10.1016/j.jmva.2008.02.009),
   *Journal of Multivariate Analysis* 99 (2008), 2172-2184.
2. J. Averous, C. Genest and S. C. Kochar, [On the dependence structure of order
   statistics](https://doi.org/10.1016/j.jmva.2004.03.004), *Journal of Multivariate Analysis* 94 (2005), 159-171.
3. B.-E. Khaledi and S. Kochar, [Dependence orderings for generalized order
   statistics](https://doi.org/10.1016/j.spl.2005.04.023), *Statistics and Probability Letters* 73 (2005), 357-367.
4. I. Arab, M. Hadjikyriakou and P. E. Oliveira, [Non-comparability with respect to the convex transform order with
   applications](https://arxiv.org/abs/1909.03024), *Journal of Applied Probability* 57 (2020), 1339-1348.
5. S. Kochar and F. L. Spizzichino, [Dependence among order statistics for time-transformed exponential
   models](https://doi.org/10.1017/S0269964823000190), *Probability in the Engineering and Informational Sciences* 38 (2024), 387-402.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite
this work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
