# E1c — template transfer vs Protenix, head to head. Template transfer is dead.

2026-11-05. Data: `work/e1c_headtohead.csv`.

## The test

Protenix `protenix_base_20250630_v1.0.0`, 5 seeds × 5 samples, medoid over
PoseBusters-passing samples — the production recipe — run on the **same 114 LOO target
compounds** as E1b and scored against the **same reference complexes** with the **same
scorer**. 2,850 samples, ~3.8 h on the local GPU.

## The result

| | template transfer (E1b) | Protenix 25 samples |
|---|---|---|
| **overall (114)** | 44 hits (**38.6%**) | 84 hits (**73.7%**) |

By template similarity:

| band | n | transfer | Protenix | transfer-only wins | Protenix-only wins |
|---|---|---|---|---|---|
| 0.3–0.5 | 43 | 12% | 56% | 2 | 21 |
| 0.5–0.6 | 24 | 50% | 71% | 1 | 6 |
| 0.6–0.7 | 17 | 47% | 94% | 0 | 8 |
| ≥0.7 | 30 | 63% | 90% | 1 | 9 |

**Protenix wins every band, including the one where transfer is strongest.** Across all
114 compounds transfer rescues only **4** that Protenix misses, while Protenix rescues 44
that transfer misses.

## Is this just memorisation?

It is the obvious objection — these are pre-cutoff structures Protenix was trained on — and
it was the reason for running the test this way. Two things say the answer is "partly, but
it does not rescue transfer":

- Only **5 of the 114** LOO targets are post-cutoff, too few to resolve anything. On those
  five Protenix still leads 4–2.
- Transfer's own score is **cutoff-independent**, as it must be for a method that is not
  learned: 39% on the 109 pre-cutoff targets, 40% on the 5 post-cutoff ones. That internal
  consistency means transfer's ~39% overall / ~63% at ≥0.7 are honest blind numbers.

The memorisation effect on Protenix is real and large — 73% here against **50%** on the
14 clean post-cutoff active-site benchmark compounds. So the fair blind comparison at
similarity ≥0.7 is roughly transfer 63% against Protenix somewhere between 50% and 90%.

**But that range cannot be split in transfer's favour, because of what the variable means.**
A compound with a high-similarity public template is, by construction, a compound whose
close analogue sits in Protenix's training set. Template availability and co-folding
in-domain-ness are the *same variable*. Transfer is most accurate exactly where co-folding
is also strongest — which is what *Runs N' Poses* reports (accuracy highest in the top
training-similarity bin) and what the Scigantic write-up measured (+16 points for Protenix
in that same top bin). There is no band where transfer has an edge to exploit.

## Verdict

**Do not adopt template-restrained transfer.** It loses in every similarity band; its best
band is the band where the generator is strongest; and it would rescue 4 compounds in 114
while costing 44. E1, E1b and the template-pool extension are all closed.

This removes the plan's number-one lever. What it leaves standing is worth stating plainly:
the 242 compounds with good templates were never the problem — they are the in-domain,
easy part of the set, and Protenix already handles them well. The problem is the
**158 template-less compounds, 60 of them fragments**, which are template-less precisely
because they are out-of-domain for the generator too.

## Revised plan

1. **Submit the Protenix package.** Now overdue and now the only route to a real number.
   Everything below is better decided against a live score.
2. **Second generator — OpenBind-0** (Apache-2.0 weights, OpenFold3-based, June-2025
   cutoff, inference-time chemical steering). The organisers' 64.5% baseline is a
   *single-sample* run; at 25 samples with medoid selection it is the most credible
   remaining source of gain, and it is a genuinely different model from Protenix rather
   than a reweighting of the same samples.
3. **DiffDock for the ~14 genuine secondary-site fragments** — unchanged in value, now
   relatively more important, and testable on the 11 benchmark references where Protenix
   scores 0/11.
4. **Deeper sampling on the hard subset only** — more seeds for the 158 template-less
   compounds rather than uniformly.
5. **Drop:** template transfer, template-pool extension, PoseBusters-as-an-end,
   lDDT-PLI work, reselection of existing Protenix samples.

## What was learned that generalises

The instinct that an experimental binding mode of a close analogue must beat a generative
model was wrong here, and wrong for a structural reason worth remembering: on a target with
a dense public co-crystal record, template similarity and training-set coverage are
collinear, so a template-based method and a co-folding model are strong on the *same*
compounds. Template methods pay off where the generator is weak — and on this target,
nothing is both template-rich and generator-weak.
