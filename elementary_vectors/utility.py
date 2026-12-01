"""
Utility functions
=================
"""

#############################################################################
#  Copyright (C) 2026                                                       #
#          Marcus S. Aichmayr (aichmayr@mathematik.uni-kassel.de)           #
#                                                                           #
#  Distributed under the terms of the GNU General Public License (GPL)      #
#  either version 3, or (at your option) any later version                  #
#                                                                           #
#  http://www.gnu.org/licenses/                                             #
#############################################################################

from itertools import combinations
from typing import Iterator, List

from sage.combinat.combination import Combinations
from sage.rings.fraction_field import FractionField_generic
from sage.structure.element import parent


def is_constant(expression):
    r"""
    Return whether this expression is constant.

    Symbolic expressions are considered constant if they do not depend on any variables.
    The same holds for polynomials and for elements of their fraction fields.

    EXAMPLES::

        sage: from elementary_vectors.utility import is_constant
        sage: is_constant(5)
        True
        sage: var('a, b')
        (a, b)
        sage: is_constant(a)
        False
        sage: is_constant(-a)
        False
        sage: is_constant(b^2 - a)
        False
        sage: is_constant(SR(5))
        True

    Elements of fraction fields are supported::

        sage: R.<x> = QQ[]
        sage: is_constant(1 / x)
        False
        sage: is_constant(x / x)
        True
    """
    if hasattr(expression, "variables"):
        return not bool(expression.variables())
    if isinstance(parent(expression), FractionField_generic):
        return is_constant(expression.numerator()) and is_constant(expression.denominator())
    return True


class ReversibleCombinations:
    r"""
    Combinations of ``k`` elements of ``range(n)`` in lexicographic order.

    Iterating in reverse order is much faster than with ``reversed(Combinations(n, k))``.

    EXAMPLES::

        sage: from elementary_vectors.utility import ReversibleCombinations
        sage: C = ReversibleCombinations(4, 2)
        sage: C
        Combinations of [0, 1, 2, 3] of length 2
        sage: list(C)
        [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]
        sage: list(reversed(C))
        [[2, 3], [1, 3], [1, 2], [0, 3], [0, 2], [0, 1]]
        sage: C.random_element() # random
        [1, 3]

    TESTS:

    The reverse order is the same as for ``Combinations``::

        sage: all(
        ....:     list(reversed(ReversibleCombinations(n, k))) == list(reversed(Combinations(n, k)))
        ....:     for n in range(7) for k in range(n + 2)
        ....: )
        True
    """
    def __init__(self, n: int, k: int) -> None:
        self.n = n
        self.k = k
        self._combinations = Combinations(n, k)

    def __repr__(self) -> str:
        return repr(self._combinations)

    def __iter__(self) -> Iterator[List[int]]:
        return iter(self._combinations)

    def __reversed__(self) -> Iterator[List[int]]:
        r"""
        Iterate in reverse lexicographic order.

        This is the lexicographic order of the complements.
        """
        if not 0 <= self.k <= self.n:
            return
        elements = set(range(self.n))
        for complement in combinations(range(self.n), self.n - self.k):
            yield sorted(elements.difference(complement))

    def random_element(self) -> List[int]:
        return self._combinations.random_element()
