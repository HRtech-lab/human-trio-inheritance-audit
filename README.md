# Human Trio Inheritance Audit

A computational genomics tool for reviewing Mendelian consistency in called
human autosomal variants. It takes an existing multisample VCF and a table
of parent-child trios. It reports which records can be evaluated, which
genotypes disagree with the pedigree, and why the other records were excluded.

## Install and run

Requires Python 3.10 or later. There are no runtime dependencies.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
trio-audit --vcf examples/calls.vcf --trios examples/families.tsv --output audit
python -m unittest discover -s tests -v
```

The fixture has two siblings with a shared pair of parents. It includes
eight eligible autosomal records. Five records can be assessed for the first
child, with two inconsistencies. Six can be assessed for the second child,
with zero inconsistencies. The fixture deliberately includes missing calls,
low-quality evidence and incompatible inheritance. The packaged results are
in `examples/expected/`.

## File formats

Provide a tab-delimited pedigree with a header of `family`, `child`, `father`
and `mother`. The three sample identifiers must match the VCF header exactly.
A parent may occur in several rows. Each child may have one trio entry.

The VCF can be plain text or gzip/BGZF compressed. It is scanned sequentially.
The audit covers autosomes 1 to 22 with numeric or `chr` names, and
sequence alleles consisting of A, C, G and T. It handles multiallelic records
as written in the VCF, including indels represented as sequences.
It skips sex chromosomes, non-primary contigs, symbolic alleles and sites
with a failed FILTER. Both `PASS` and `.` are eligible at the record level.

The default quality thresholds require sample-level DP of at least 8 and GQ
of at least 20 for every member. A missing required value produces a separate
exclusion reason. Set either threshold to zero to disable its gate.

## Method and interpretation

A genotype is consistent when one allele from each parent can produce the
child's diploid genotype. When the child is heterozygous and only one such
pair is possible, the report counts a resolved parent of origin. Child
genotype order and VCF phase separators have no effect on the audit.

Inconsistent records are grouped by whether any called child allele is
absent from both parents or the two called alleles cannot be contributed by
different parents. These are patterns in submitted genotypes. They can
reflect calling artefacts, missing parental evidence or an incorrect
pedigree. Confirmation of a de novo variant requires additional evidence.

The inconsistency rate uses assessed records as its denominator. For each
eligible record, the audit records exactly one primary status. If multiple
exclusions apply, the priority is missing genotype, non-diploid genotype,
unavailable quality, then low quality. The summary also reports all reasons
seen per trio, so those secondary counts can exceed the excluded record count.

| Output | Contents |
| --- | --- |
| `report.md` | Review table with assessed counts and inconsistency rates |
| `summary.json` | Filters, site counts, trio identifiers and exclusion counts |
| `inconsistencies.tsv` | Coordinates, genotype strings and disagreement patterns |

This research tool works on recorded calls. It supports standard diploid
autosomal inheritance and does not model sex-linked inheritance, copy-number
changes, mosaicism or haplotype-equivalent representations across records.
The bundled validation uses deterministic synthetic calls.

## References

- [GA4GH VCF specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf)
- [BCFtools Mendelian consistency plugin](https://samtools.github.io/bcftools/howtos/plugin.mendelian.html)
