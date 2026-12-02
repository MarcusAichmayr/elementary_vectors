r"""
Circuits and cocircuits
=======================

Elementary vectors are support minimal vectors of a subspace.
They are also called *circuits*.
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

from typing import Optional, List, Iterator

from sage.combinat.combination import Combinations
from sage.matrix.constructor import Matrix
from sage.modules.free_module_element import vector
from sage.structure.sage_object import SageObject

from .utility import ReversibleCombinations, is_constant


def circuits(matrix: Matrix, prevent_multiples: bool = True) -> List[vector]:
    r"""
    Compute the circuits of a matrix.

    INPUT:

    - ``matrix`` -- a matrix
    - ``prevent_multiples`` -- a boolean (default: ``True``);
      if false, the list can contain several multiples of the same circuit

    OUTPUT:
    Return the circuits of this matrix.
    These are the nonzero support-minimal elements in the kernel.

    .. SEEALSO::

        - :func:`cocircuits`

    EXAMPLES::

        sage: from elementary_vectors import *
        sage: P = matrix([[1, 2, 0, 0], [0, 1, 2, 3]])
        sage: P
        [1 2 0 0]
        [0 1 2 3]
        sage: circuits(P)
        [(4, -2, 1, 0), (6, -3, 0, 1), (0, 0, -3, 2)]
        sage: circuits(P, prevent_multiples=False)
        [(4, -2, 1, 0), (6, -3, 0, 1), (0, 0, -3, 2), (0, 0, -6, 4)]

    Variables are also supported::

        sage: var('a, b')
        (a, b)
        sage: P = matrix([[1, 2, a, 0], [0, 1, 2, b]])
        sage: P
        [1 2 a 0]
        [0 1 2 b]
        sage: circuits(P)
        [(-a + 4, -2, 1, 0), (2*b, -b, 0, 1), (a*b, 0, -b, 2), (0, a*b, -2*b, -a + 4)]

    Matrices over the polynomial ring work, too::

        sage: R = PolynomialRing(ZZ, "x")
        sage: x = R.gen()
        sage: P = matrix([[1, 2, x, 0], [0, 1, 2, x]])
        sage: P
        [1 2 x 0]
        [0 1 2 x]
        sage: circuits(P)
        [(-x + 4, -2, 1, 0), (2*x, -x, 0, 1), (x^2, 0, -x, 2), (0, x^2, -2*x, -x + 4)]
        sage: R = PolynomialRing(ZZ, "x, y")
        sage: x, y = R.gens()
        sage: P = matrix([[x, y, 0, 0], [0, 1, 2, 3]])
        sage: P
        [x y 0 0]
        [0 1 2 3]
        sage: circuits(P)  # needs sage.libs.singular
        [(2*y, -2*x, x, 0), (3*y, -3*x, 0, x), (0, 0, -3*x, 2*x)]
    """
    return CircuitEnumerator(matrix).circuits(prevent_multiples=prevent_multiples)


def cocircuits(matrix: Matrix, prevent_multiples: bool = True) -> List[vector]:
    r"""
    Compute the cocircuits of a matrix.

    INPUT:

    - ``matrix`` -- a matrix
    - ``prevent_multiples`` -- a boolean (default: ``True``);
      if false, the list can contain several multiples of the same cocircuit

    OUTPUT:
    Return the cocircuits of this matrix.
    These are the nonzero support-minimal elements in the row space.

    .. SEEALSO::

        - :func:`circuits`

    EXAMPLES::

        sage: from elementary_vectors import *
        sage: P = matrix([[1, 2, 0, 0], [0, 1, 2, 3]])
        sage: P
        [1 2 0 0]
        [0 1 2 3]
        sage: cocircuits(P)
        [(0, -1, -2, -3), (1, 0, -4, -6), (2, 4, 0, 0)]
        sage: cocircuits(P, prevent_multiples=False)
        [(0, -1, -2, -3), (1, 0, -4, -6), (2, 4, 0, 0), (3, 6, 0, 0)]
    """
    return CircuitEnumerator(matrix).cocircuits(prevent_multiples=prevent_multiples)


def circuit_generator(matrix: Matrix, prevent_multiples: bool = True, reverse: bool = False) -> Iterator[vector]:
    r"""
    Generator of circuits of a matrix.

    INPUT:

    - ``matrix`` -- a matrix
    - ``prevent_multiples`` -- a boolean (default: ``True``);
      if false, several multiples of the same circuit can be generated
    - ``reverse`` -- a boolean (default: ``False``);
      if true, the index sets of ``rank + 1`` columns (see :meth:`CircuitEnumerator.circuit`)
      are processed in reverse lexicographic order

    OUTPUT:
    A generator of the circuits of this matrix.
    These are the nonzero support-minimal elements in the kernel.

    EXAMPLES::

        sage: from elementary_vectors.elements import circuit_generator
        sage: P = matrix([[1, 2, 0, 0], [0, 1, 2, 3]])
        sage: P
        [1 2 0 0]
        [0 1 2 3]
        sage: list(circuit_generator(P))
        [(4, -2, 1, 0), (6, -3, 0, 1), (0, 0, -3, 2)]
        sage: list(circuit_generator(P, reverse=True))
        [(0, 0, -6, 4), (6, -3, 0, 1), (4, -2, 1, 0)]
    """
    return CircuitEnumerator(matrix).circuit_generator(prevent_multiples=prevent_multiples, reverse=reverse)


def cocircuit_generator(matrix: Matrix, prevent_multiples: bool = True, reverse: bool = False) -> Iterator[vector]:
    r"""
    Generator of cocircuits of a matrix.

    INPUT:

    - ``matrix`` -- a matrix
    - ``prevent_multiples`` -- a boolean (default: ``True``);
      if false, several multiples of the same cocircuit can be generated
    - ``reverse`` -- a boolean (default: ``False``);
      if true, the index sets of ``rank - 1`` columns (see :meth:`CircuitEnumerator.cocircuit`)
      are processed in reverse lexicographic order

    OUTPUT:
    A generator of the cocircuits of this matrix.
    These are the nonzero support-minimal elements in the row space.

    EXAMPLES::

        sage: from elementary_vectors.elements import cocircuit_generator
        sage: P = matrix([[1, 2, 0, 0], [0, 1, 2, 3]])
        sage: P
        [1 2 0 0]
        [0 1 2 3]
        sage: list(cocircuit_generator(P))
        [(0, -1, -2, -3), (1, 0, -4, -6), (2, 4, 0, 0)]
        sage: list(cocircuit_generator(P, reverse=True))
        [(3, 6, 0, 0), (1, 0, -4, -6), (0, -1, -2, -3)]
    """
    return CircuitEnumerator(matrix).cocircuit_generator(prevent_multiples=prevent_multiples, reverse=reverse)


def circuit_kernel_matrix(matrix: Matrix) -> Matrix:
    """
    Right kernel matrix based on circuits (division-free).

    OUTPUT:
    Returns a right kernel matrix whose rows are circuits of the input.
    Its entries are maximal minors (or zero), with no divisions required.
    It also works for matrices with variables.

    .. NOTE::

        Raises a ``ValueError`` if the matrix has no constant nonzero maximal minor.

    EXAMPLES::

        sage: from elementary_vectors import *
        sage: P = matrix([[1, 2, 0, 0, 0], [0, 1, 2, -3, 0]])
        sage: P
        [ 1  2  0  0  0]
        [ 0  1  2 -3  0]
        sage: circuit_kernel_matrix(P)
        [ 4 -2  1  0  0]
        [-6  3  0  1  0]
        [ 0  0  0  0  1]
        sage: P = matrix([[1, 1, -1, -1, 0], [2, 1, -1, 0, 1], [1, 1, 1, 1, 1]])
        sage: P
        [ 1  1 -1 -1  0]
        [ 2  1 -1  0  1]
        [ 1  1  1  1  1]
        sage: circuit_kernel_matrix(P)
        [-2  2 -2  2  0]
        [-2  1 -1  0  2]
        sage: var('a')
        a
        sage: P = matrix([[1, 0, 1, -1, 0], [0, 1, a, 1, -1]])
        sage: P
        [ 1  0  1 -1  0]
        [ 0  1  a  1 -1]
        sage: circuit_kernel_matrix(P)
        [-1 -a  1  0  0]
        [ 1 -1  0  1  0]
        [ 0  1  0  0  1]

    TESTS::

        sage: circuit_kernel_matrix(identity_matrix(3, 3))
        []
        sage: _.dimensions()
        (0, 3)
        sage: circuit_kernel_matrix(matrix(0, 3))
        [1 0 0]
        [0 1 0]
        [0 0 1]

    ::

        sage: P = matrix([[0, 1], [0, 1]])
        sage: circuit_kernel_matrix(P)
        [1 0]

    Minors with variables are not used, also over fraction fields::

        sage: R.<x> = QQ[]
        sage: P = matrix(R.fraction_field(), [[x, 1, 1]])
        sage: circuit_kernel_matrix(P)
        [ 1 -x  0]
        [ 0  1 -1]
    """
    ce = CircuitEnumerator(matrix)

    rank = ce.rank
    length = ce.length

    if rank == length:
        return Matrix(matrix.base_ring(), 0, length)

    for indices_minor in Combinations(length, rank):
        minor = ce.minor(indices_minor)
        if is_constant(minor) and minor != 0:
            return Matrix(ce.circuit(indices) for indices in ce._index_sets_from_minor(indices_minor, kernel=True))
    raise ValueError("Matrix has no constant nonzero maximal minor.")


def degenerate_circuits(matrix: Matrix) -> list[vector]:
    r"""
    Compute degenerate circuits of a matrix.

    OUTPUT:
    Return a list of degenerate circuits of the matrix.
    These are the nonzero support-minimal elements in the kernel
    with support smaller than rank + 1.

    EXAMPLES::

        sage: from elementary_vectors import *
        sage: P = matrix([[1, 0, 1, 0], [0, 0, 1, 1]])
        sage: P
        [1 0 1 0]
        [0 0 1 1]
        sage: degenerate_circuits(P)
        [(0, -1, 0, 0)]
        sage: P = matrix([[1, 1, 1, 0], [0, 1, 1, 1]])
        sage: P
        [1 1 1 0]
        [0 1 1 1]
        sage: degenerate_circuits(P)
        [(0, -1, 1, 0)]
    """
    return CircuitEnumerator(matrix).degenerate_circuits()


def degenerate_cocircuits(matrix: Matrix) -> list[vector]:
    r"""
    Compute degenerate cocircuits of a matrix.

    OUTPUT:
    Return a list of degenerate cocircuits of the matrix.
    These are the nonzero support-minimal elements in the row space
    with support smaller than length - rank + 1,
    where length is the number of columns.

    EXAMPLES::

        sage: from elementary_vectors import *
        sage: P = matrix([[1, 0, 1, 0], [0, 0, 1, 1]])
        sage: P
        [1 0 1 0]
        [0 0 1 1]
        sage: degenerate_cocircuits(P)
        [(0, 0, -1, -1), (1, 0, 0, -1), (1, 0, 1, 0)]
        sage: P = matrix([[1, 1, 1, 0], [0, 1, 1, 1]])
        sage: P
        [1 1 1 0]
        [0 1 1 1]
        sage: degenerate_cocircuits(P)
        [(1, 0, 0, -1)]
    """
    return CircuitEnumerator(matrix).degenerate_cocircuits()


class CircuitEnumerator(SageObject):
    r"""
    A class used to compute circuits and cocircuits.

    If you want to compute circuits *and* cocircuits of the same matrix,
    use this class instead of the functions :func:`circuits` and :func:`cocircuits`
    since they share computed maximal minors.
    Also use this class if you want to compute individual circuits or cocircuits.

    .. NOTE::

        - Whenever a maximal minor is computed, it is stored in a dictionary for efficient reuse.
          It is also stored whether the minor is zero.
          Hence, create a new object if assumptions on variables are changed.
        - If the provided matrix is not full rank, it is replaced by a full-rank one.

    EXAMPLES::

        sage: from elementary_vectors import *
        sage: P = matrix([[1, 2, 4, 1, -1], [0, 1, 2, 3, 4]])
        sage: ce = CircuitEnumerator(P)
        sage: ce
        Circuit enumerator of 2x5 matrix
        sage: ce.circuits()
        [(0, -2, 1, 0, 0),
         (5, -3, 0, 1, 0),
         (9, -4, 0, 0, 1),
         (10, 0, -3, 2, 0),
         (18, 0, -4, 0, 2),
         (7, 0, 0, -4, 3),
         (0, 7, 0, -9, 5),
         (0, 0, 7, -18, 10)]
        sage: ce.circuits(prevent_multiples=False)
        [(0, -2, 1, 0, 0),
         (5, -3, 0, 1, 0),
         (9, -4, 0, 0, 1),
         (10, 0, -3, 2, 0),
         (18, 0, -4, 0, 2),
         (7, 0, 0, -4, 3),
         (0, 10, -5, 0, 0),
         (0, 18, -9, 0, 0),
         (0, 7, 0, -9, 5),
         (0, 0, 7, -18, 10)]
        sage: ce.cocircuits()
        [(0, -1, -2, -3, -4), (1, 0, 0, -5, -9), (3, 5, 10, 0, -7), (4, 9, 18, 7, 0)]
        sage: ce.cocircuits(prevent_multiples=False)
        [(0, -1, -2, -3, -4),
         (1, 0, 0, -5, -9),
         (2, 0, 0, -10, -18),
         (3, 5, 10, 0, -7),
         (4, 9, 18, 7, 0)]

    We compute individual elements::

        sage: ce.minor([0, 2])
        2
        sage: ce.circuit([0, 2, 3])
        (10, 0, -3, 2, 0)
        sage: ce.cocircuit([0])
        (0, -1, -2, -3, -4)
        sage: ce.random_circuit() # random
        (0, 0, 7, -18, 10)
        sage: ce.random_cocircuit() # random
        (3, 5, 10, 0, -7)

    Now, we consider an example that involves many zero minors::

        sage: P = matrix([[1, 2, 4, 0], [0, 1, 2, 0]])
        sage: P.minors(2)
        [1, 2, 0, 0, 0, 0]
        sage: ce = CircuitEnumerator(P)
        sage: ce.circuits()
        [(0, -2, 1, 0), (0, 0, 0, 1)]

    TESTS:

    Over rings like ``ZZ['x']``, Sage computes echelon forms only over the fraction field.
    Matrices without full rank work there, too::

        sage: R.<x> = ZZ[]
        sage: P = matrix(R, [[x, 1, 0], [x^2, x, 0]])
        sage: ce = CircuitEnumerator(P)
        sage: ce
        Circuit enumerator of 1x3 matrix
        sage: ce.circuits()
        [(1, -x, 0), (0, 0, -x)]
    """
    def __init__(self, matrix: Matrix) -> None:
        try:
            self.matrix = matrix.matrix_from_rows(matrix.pivot_rows())
        except NotImplementedError:
            try:  # for instance over ZZ['x'], echelon forms are only available over the fraction field
                fraction_field_matrix = matrix.change_ring(matrix.base_ring().fraction_field())
                self.matrix = matrix.matrix_from_rows(fraction_field_matrix.pivot_rows())
            except (TypeError, NotImplementedError) as exc:  # no fraction field
                if all(
                    matrix.matrix_from_columns(indices).det() == 0
                    for indices in Combinations(matrix.ncols(), matrix.nrows())
                ):
                    raise ValueError("Provide a matrix with maximal rank.") from exc
                self.matrix = matrix
        self.rank, self.length = self.matrix.dimensions()
        self._all_indices = frozenset(range(self.length))
        self.ring = matrix.base_ring()
        self._free_module = self.ring ** self.length
        self._minors = {}
        self._zero_minors = set()

        self._set_combinations_kernel()
        self._set_combinations_row_space()
        self._marked_minors_kernel = set()
        self._marked_minors_row_space = set()

    def _repr_(self) -> str:
        return f"Circuit enumerator of {self.rank}x{self.length} matrix"

    def _set_combinations_kernel(self, combinations: Optional[Combinations] = None) -> None:
        r"""Set or reset combinations for elements in the kernel."""
        if combinations is None:
            self._combinations_kernel = ReversibleCombinations(self.length, self.rank + 1)
        else:
            self._combinations_kernel = combinations

    def _set_combinations_row_space(self, combinations: Optional[Combinations] = None) -> None:
        r"""Set or reset combinations for elements in the row space."""
        if combinations is None:
            self._combinations_row_space = ReversibleCombinations(self.length, self.rank - 1)
        else:
            self._combinations_row_space = combinations

    def minor(self, indices: List[int]):
        r"""
        Compute a minor given by (sorted) indices.

        .. NOTE::

            The minor is cached for efficient reuse.

        TESTS::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 4, 1, -1], [0, 1, 2, 3, 4]])
            sage: ce = CircuitEnumerator(P)
            sage: ce._minors
            {}
            sage: ce.minor([0, 1])
            1
            sage: ce._minors
            {(0, 1): 1}
            sage: ce.minor([2, 4])
            18
            sage: ce._minors
            {(0, 1): 1, (2, 4): 18}
            sage: ce.minor([0, 1, 2])
            Traceback (most recent call last):
            ...
            ValueError: Indices (0, 1, 2) should have size 2 and not 3.

        It is remembered which minors are zero, so each minor is compared with zero only once::

            sage: ce.minor([1, 2])
            0
            sage: ce._zero_minors
            {(1, 2)}
        """
        indices = tuple(indices)
        minor = self._minors.get(indices)
        if minor is None:
            try:
                minor = self._compute_minor(indices)
                self._minors[indices] = minor
            except ValueError as e:
                raise ValueError(f"Indices {indices} should have size {self.rank} and not {len(indices)}.") from e
            if minor == 0:
                self._zero_minors.add(indices)
        return minor

    def _compute_minor(self, indices: tuple[int]):
        return self.matrix.matrix_from_columns(indices).det()

    def minors(self) -> list:
        r"""
        Return a list of all maximal minors of the matrix.

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 0, 0], [0, 1, 2, 3]])
            sage: ce = CircuitEnumerator(P)
            sage: ce.minors()
            [1, 2, 3, 4, 6, 0]
        """
        return [self.minor(indices) for indices in Combinations(self.length, self.rank)]

    def compute_minors(self) -> None:
        r"""Compute all maximal minors of the matrix."""
        for indices in Combinations(self.length, self.rank):
            self.minor(indices)

    def circuit(self, indices: List[int], prevent_multiple: bool = False) -> vector:
        r"""
        Compute the circuit corresponding to a list of indices.

        INPUT:

        - ``indices`` -- a list of ``rank + 1`` integers
        - ``prevent_multiple`` -- a boolean

        Return the circuit corresponding to the given indices.

        If ``prevent_multiple`` is true, a ``MultipleException`` (a ``ValueError``)
        is raised if this circuit shares a zero minor with a circuit
        computed before with ``prevent_multiple=True``.
        These two circuits are then multiples of each other.
        This detects every multiple if all index sets are processed in lexicographic order,
        as in :meth:`circuit_generator`. Otherwise, a multiple may be missed.

        .. NOTE::

            Raises a ``ValueError`` if the indices correspond to the zero vector.

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 4, 0], [0, 1, 2, 0]])
            sage: ce = CircuitEnumerator(P)

        In this example, circuits require 3 indices::

            sage: ce.circuit([0, 1, 2])
            (0, -2, 1, 0)
            sage: ce.circuit([1, 2, 3])
            Traceback (most recent call last):
            ...
            ZeroVectorException: The indices [1, 2, 3] correspond to the zero vector.

        If ``prevent_multiple`` is true, a multiple of a circuit computed before is rejected::

            sage: ce.circuit([0, 1, 3], prevent_multiple=True)
            (0, 0, 0, 1)
            sage: ce.circuit([0, 2, 3], prevent_multiple=True)
            Traceback (most recent call last):
            ...
            MultipleException: Indices [0, 2, 3] produce a nonzero multiple of a previously computed circuit.

        TESTS:

        The indices can also be given as a tuple::

            sage: ce.circuit((0, 1, 2))
            (0, -2, 1, 0)

        The order of the indices does not matter::

            sage: ce.circuit([2, 1, 0])
            (0, -2, 1, 0)
            sage: ce.circuit([3, 2, 0], prevent_multiple=True)
            Traceback (most recent call last):
            ...
            MultipleException: Indices [0, 2, 3] produce a nonzero multiple of a previously computed circuit.

        The indices are checked::

            sage: ce.circuit([0, 1])
            Traceback (most recent call last):
            ...
            ValueError: Indices [0, 1] should have size 3 and not 2.
            sage: ce.circuit([0, 1, 1])
            Traceback (most recent call last):
            ...
            ValueError: Indices [0, 1, 1] should be distinct.
            sage: ce.circuit([-1, 0, 1])
            Traceback (most recent call last):
            ...
            ValueError: Indices [-1, 0, 1] should be between 0 and 3.
        """
        self._check_indices(indices, kernel=True)
        return self._element(sorted(indices), kernel=True, marked_minors=self._marked_minors_kernel if prevent_multiple else None)

    def cocircuit(self, indices: List[int], prevent_multiple: bool = False) -> vector:
        r"""
        Compute the cocircuit corresponding to a list of indices.

        INPUT:

        - ``indices`` -- a list of ``rank - 1`` integers
        - ``prevent_multiple`` -- a boolean

        Return the cocircuit corresponding to the given indices.

        If ``prevent_multiple`` is true, a ``MultipleException`` (a ``ValueError``)
        is raised if this cocircuit shares a zero minor with a cocircuit
        computed before with ``prevent_multiple=True``.
        These two cocircuits are then multiples of each other.
        This detects every multiple if all index sets are processed in lexicographic order,
        as in :meth:`cocircuit_generator`. Otherwise, a multiple may be missed.

        .. NOTE::

            Raises a ``ValueError`` if the indices correspond to the zero vector.

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 4, 0], [0, 1, 2, 0]])
            sage: ce = CircuitEnumerator(P)

        In this example, cocircuits require 1 index::

            sage: ce.cocircuit([0])
            (0, -1, -2, 0)
            sage: ce.cocircuit([3])
            Traceback (most recent call last):
            ...
            ZeroVectorException: The indices [3] correspond to the zero vector.

        TESTS:

        The indices can also be given as a tuple::

            sage: ce.cocircuit((0,))
            (0, -1, -2, 0)

        The indices are checked::

            sage: ce.cocircuit([0, 1])
            Traceback (most recent call last):
            ...
            ValueError: Indices [0, 1] should have size 1 and not 2.

        Circuits and cocircuits computed with ``prevent_multiple=True`` are recorded separately::

            sage: ce.circuit([0, 1, 3], prevent_multiple=True)
            (0, 0, 0, 1)
            sage: ce.cocircuit([0], prevent_multiple=True)
            (0, -1, -2, 0)
        """
        self._check_indices(indices, kernel=False)
        return self._element(indices, kernel=False, marked_minors=self._marked_minors_row_space if prevent_multiple else None)

    def _check_indices(self, indices: List[int], kernel: bool) -> None:
        r"""Raise a ``ValueError`` if the indices cannot be used for a circuit (``kernel``) or a cocircuit."""
        size = self.rank + 1 if kernel else self.rank - 1
        if len(indices) != size:
            raise ValueError(f"Indices {indices} should have size {size} and not {len(indices)}.")
        index_set = set(indices)
        if not index_set <= self._all_indices:
            raise ValueError(f"Indices {indices} should be between 0 and {self.length - 1}.")
        if len(index_set) != size:
            raise ValueError(f"Indices {indices} should be distinct.")

    def _element(self, indices: List[int], kernel: bool, marked_minors: Optional[set] = None) -> vector:
        r"""
        Compute the (co)circuit corresponding to a list of indices.

        INPUT:

        - ``indices`` -- a list of ``rank - 1`` (for elements in the row space)
                         or ``rank + 1`` (for elements in the kernel) integers
        - ``kernel`` -- a boolean
        - ``marked_minors`` -- a set of zero minors (optional)

        If ``kernel`` is true, return a circuit and otherwise a cocircuit.

        If ``marked_minors`` is given, a ``ValueError`` is raised if a multiple
        of this element has been computed before.
        The zero minors corresponding to this element are added to this set.

        .. NOTE::

            Raises a ``ValueError`` if the indices correspond to the zero vector.

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 4, 0], [0, 1, 2, 0]])
            sage: ce = CircuitEnumerator(P)
            sage: zero_minors = []
            sage: ce._element_kernel([1, 2, 3], zero_minors) is None
            True
            sage: zero_minors
            [(2, 3), (1, 3), (1, 2)]
            sage: zero_minors = []
            sage: ce._element_row_space([3], zero_minors) is None
            True
            sage: zero_minors
            [(0, 3), (1, 3), (2, 3)]
        """
        zero_minors = []
        if kernel:
            element = self._element_kernel(indices, zero_minors)
        else:
            element = self._element_row_space(indices, zero_minors)
        if element is None:
            raise ZeroVectorException(f"The indices {indices} correspond to the zero vector.")

        if marked_minors is not None:
            is_multiple = not marked_minors.isdisjoint(zero_minors)
            marked_minors.update(zero_minors)
            if is_multiple:
                raise MultipleException(f"Indices {indices} produce a nonzero multiple of a previously computed circuit.")
        return element

    def _element_kernel(self, indices: List[int], zero_minors: list) -> Optional[vector]:
        r"""Return the element or ``None`` if all minors are zero. Zero minors are appended to the list."""
        element = None
        for pos in range(self.rank + 1):
            indices_minor = list(indices)
            i = indices_minor.pop(pos)
            indices_minor = tuple(indices_minor)
            minor = self.minor(indices_minor)
            if indices_minor in self._zero_minors:
                zero_minors.append(indices_minor)
                continue
            if element is None:
                element = self._zero_element()
            # check whether pos is even or odd
            self._set_element_entry(element, i, -minor if (pos & 1) else minor)
        return element

    def _element_row_space(self, indices: List[int], zero_minors: list) -> Optional[vector]:
        r"""Return the element or ``None`` if all minors are zero. Zero minors are appended to the list."""
        element = None
        pos = 0
        for i in range(self.length):
            if i in indices:
                pos += 1
                continue
            indices_minor = tuple(sorted([*indices, i]))
            minor = self.minor(indices_minor)
            if indices_minor in self._zero_minors:
                zero_minors.append(indices_minor)
                continue
            if element is None:
                element = self._zero_element()
            # check whether pos is even or odd
            self._set_element_entry(element, i, -minor if (pos & 1) else minor)
        return element

    def random_circuit(self) -> Optional[vector]:
        r"""
        Return a random circuit

        .. NOTE::

            If no circuit exists or the zero vector has been generated, ``None`` is returned.

        TESTS:

        The identity matrix has no circuits, and the index set ``[1, 2, 3]`` gives the zero vector::

            sage: from elementary_vectors import *
            sage: CircuitEnumerator(identity_matrix(3)).random_circuit() is None
            True
            sage: ce = CircuitEnumerator(matrix([[1, 2, 4, 0], [0, 1, 2, 0]]))
            sage: ce._set_combinations_kernel(Combinations([1, 2, 3], 3))
            sage: ce.random_circuit() is None
            True

        Other errors are not hidden::

            sage: ce._set_combinations_kernel(Combinations(4, 2))
            sage: ce.random_circuit()
            Traceback (most recent call last):
            ...
            ValueError: Indices ... should have size 3 and not 2.
        """
        try:
            indices = self._combinations_kernel.random_element()
        except ValueError:  # no index sets, so no circuits exist
            return None
        try:
            return self.circuit(indices)
        except ZeroVectorException:
            return None

    def random_cocircuit(self) -> Optional[vector]:
        r"""
        Return a random cocircuit

        .. NOTE::

            If no cocircuit exists or the zero vector has been generated, ``None`` is returned.

        TESTS:

        A matrix without rows has no cocircuits, and the index set ``[3]`` gives the zero vector::

            sage: from elementary_vectors import *
            sage: CircuitEnumerator(matrix(0, 3)).random_cocircuit() is None
            True
            sage: ce = CircuitEnumerator(matrix([[1, 2, 4, 0], [0, 1, 2, 0]]))
            sage: ce._set_combinations_row_space(Combinations([3], 1))
            sage: ce.random_cocircuit() is None
            True

        Other errors are not hidden::

            sage: ce._set_combinations_row_space(Combinations(4, 2))
            sage: ce.random_cocircuit()
            Traceback (most recent call last):
            ...
            ValueError: Indices ... should have size 1 and not 2.
        """
        try:
            indices = self._combinations_row_space.random_element()
        except ValueError:  # no index sets, so no cocircuits exist
            return None
        try:
            return self.cocircuit(indices)
        except ZeroVectorException:
            return None

    def _zero_element(self) -> vector:
        return self._free_module.zero_vector()

    @staticmethod
    def _set_element_entry(element: vector, index: int, value) -> None:
        element.set(index, value)

    def _index_sets_from_minor(self, indices_minor: List[int], kernel: bool) -> Iterator[List[int]]:
        r"""Generator of index sets corresponding to circuits involving given minor."""
        if kernel:
            for i in range(self.length):
                if i in indices_minor:
                    continue
                yield sorted(indices_minor + [i])
        else:
            yield from Combinations(indices_minor, self.rank - 1)

    def circuit_generator(self, prevent_multiples: bool = True, reverse: bool = False) -> Iterator[vector]:
        r"""
        Return a generator of circuits

        TESTS:

        Other computations with the same enumerator do not disturb a running generator::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 4, 0], [0, 1, 2, 0]])
            sage: ce = CircuitEnumerator(P)
            sage: result = []
            sage: for circuit in ce.circuit_generator():
            ....:     result.append(circuit)
            ....:     _ = ce.cocircuits()
            sage: result
            [(0, -2, 1, 0), (0, 0, 0, 1)]

        Only zero vectors and multiples are skipped. Other errors are not hidden::

            sage: ce._set_combinations_kernel(Combinations(4, 2))
            sage: ce.circuits()
            Traceback (most recent call last):
            ...
            ValueError: Indices (1,) should have size 2 and not 1.
        """
        return self._generator(kernel=True, prevent_multiples=prevent_multiples, reverse=reverse)

    def cocircuit_generator(self, prevent_multiples: bool = True, reverse: bool = False) -> Iterator[vector]:
        r"""Return a generator of cocircuits"""
        return self._generator(kernel=False, prevent_multiples=prevent_multiples, reverse=reverse)

    def _generator(self, kernel: bool, prevent_multiples: bool, reverse: bool) -> Iterator[vector]:
        r"""Return a generator of circuits"""
        marked_minors = set() if prevent_multiples else None
        if kernel:
            combinations = self._combinations_kernel
        elif self.rank == 0:
            return
        else:
            combinations = self._combinations_row_space
        if reverse:
            combinations = reversed(combinations)
        for indices in combinations:
            try:
                yield self._element(indices, kernel=kernel, marked_minors=marked_minors)
            except (ZeroVectorException, MultipleException):
                pass

    def circuits(self, prevent_multiples: bool = True) -> List[vector]:
        r"""
        Return a list of circuits

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 0, 0], [0, 1, 2, 3]])
            sage: P
            [1 2 0 0]
            [0 1 2 3]
            sage: ce = CircuitEnumerator(P)
            sage: ce.circuits()
            [(4, -2, 1, 0), (6, -3, 0, 1), (0, 0, -3, 2)]

        TESTS::

            sage: ce = CircuitEnumerator(matrix(0, 4))
            sage: ce.circuits()
            [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
            sage: ce = CircuitEnumerator(matrix([[1, 0, 0], [0, 0, 0]]))
            sage: ce.circuits()
            [(0, -1, 0), (0, 0, -1)]
        """
        return list(self.circuit_generator(prevent_multiples=prevent_multiples))

    def cocircuits(self, prevent_multiples: bool = True) -> List[vector]:
        r"""
        Return a list of cocircuits

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 2, 0, 0], [0, 1, 2, 3]])
            sage: P
            [1 2 0 0]
            [0 1 2 3]
            sage: ce = CircuitEnumerator(P)
            sage: ce.cocircuits()
            [(0, -1, -2, -3), (1, 0, -4, -6), (2, 4, 0, 0)]
        """
        return list(self.cocircuit_generator(prevent_multiples=prevent_multiples))

    def degenerate_circuits(self) -> List[vector]:
        r"""
        Return a list of degenerate circuits

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 0, 1, 0], [0, 0, 1, 1]])
            sage: ce = CircuitEnumerator(P)
            sage: ce.degenerate_circuits()
            [(0, -1, 0, 0)]

        ::

            sage: P = matrix([[1, 1, 1, 0], [0, 1, 1, 1]])
            sage: ce = CircuitEnumerator(P)
            sage: ce.degenerate_circuits()
            [(0, -1, 1, 0)]

        We consider an example with 4 zero minors.
        There are six multiples that involve 2 of them each::

            sage: P = matrix([[1, -1, 0, 0, 1, 1], [0, 0, 1, 0, 1, 2], [0, 0, 0, 1, 1, 3]])
            sage: P
            [ 1 -1  0  0  1  1]
            [ 0  0  1  0  1  2]
            [ 0  0  0  1  1  3]
            sage: ce = CircuitEnumerator(P)
            sage: ce.degenerate_circuits()
            [(-1, -1, 0, 0, 0, 0)]
        """
        return list(self._degenerate_elements(kernel=True))

    def degenerate_cocircuits(self) -> List[vector]:
        r"""
        Return a list of degenerate cocircuits

        EXAMPLES::

            sage: from elementary_vectors import *
            sage: P = matrix([[1, 0, 1, 0], [0, 0, 1, 1]])
            sage: P
            [1 0 1 0]
            [0 0 1 1]
            sage: ce = CircuitEnumerator(P)
            sage: ce.degenerate_cocircuits()
            [(0, 0, -1, -1), (1, 0, 0, -1), (1, 0, 1, 0)]
        """
        return list(self._degenerate_elements(kernel=False))

    def _degenerate_elements(self, kernel: bool) -> Iterator[vector]:
        r"""
        Generator of circuits with smaller-than-usual support.
        """
        marked_minors = set()
        for indices_minor in Combinations(self.length, self.rank):
            self.minor(indices_minor)  # also records whether the minor is zero
            if tuple(indices_minor) not in self._zero_minors:
                continue
            if tuple(indices_minor) in marked_minors:
                continue
            for indices in self._index_sets_from_minor(indices_minor, kernel=kernel):
                try:
                    yield self._element(indices, kernel=kernel, marked_minors=marked_minors)
                    break
                except MultipleException:
                    break
                except ZeroVectorException:
                    continue


class MultipleException(ValueError):
    r"""Raised when a multiple of a previously computed circuit is detected."""


class ZeroVectorException(ValueError):
    r"""Raised when indices correspond to the zero vector."""
