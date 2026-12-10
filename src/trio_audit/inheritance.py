"""Mendelian transmission for complete, diploid autosomal genotypes."""

from dataclasses import dataclass

Alleles = tuple[int, int]


@dataclass(frozen=True)
class Transmission:
    state: str
    compatible_pairs: tuple[Alleles, ...]
    absent_alleles: tuple[int, ...]

    @property
    def resolved_origin(self) -> bool:
        if len(self.compatible_pairs) != 1:
            return False
        paternal, maternal = self.compatible_pairs[0]
        return paternal != maternal


def evaluate(child: Alleles, father: Alleles, mother: Alleles) -> Transmission:
    observed = sorted(child)
    compatible = tuple(
        sorted(
            {
                (paternal, maternal)
                for paternal in set(father)
                for maternal in set(mother)
                if sorted((paternal, maternal)) == observed
            }
        )
    )
    absent = tuple(sorted(set(child).difference(father, mother)))
    if compatible:
        state = "consistent"
    elif absent:
        state = "child_allele_absent_from_parents"
    else:
        state = "impossible_parental_combination"
    return Transmission(state, compatible, absent)
