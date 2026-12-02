r"""
Functions for sets of sign vectors
==================================
"""

#############################################################################
#  Copyright (C) 2026                                                       #
#          Marcus S. Aichmayr (aichmayr@mathematik.uni-kassel.de)           #
#          Arne Jenß (arne.jenss@uni-kassel.de)                             #
#                                                                           #
#  Distributed under the terms of the GNU General Public License (GPL)      #
#  either version 3, or (at your option) any later version                  #
#                                                                           #
#  http://www.gnu.org/licenses/                                             #
#############################################################################

from sage.combinat.posets.posets import Poset

from .partial_sign_vectors import PartialSignVector, ExtendedSignVector
from . import SignVector, zero_sign_vector
from .utility import _show_poset


def lower_closure(iterable: set[SignVector]) -> set[SignVector]:
    r"""
    Compute the lower closure of given sign vectors.

    INPUT:

    - ``iterable`` -- an iterable of sign vectors

    OUTPUT:
    Return the lower closure of ``iterable`` as a set of sign vectors.

    .. NOTE::

       The sign vector :math:`X` is in the lower closure
       of a set of sign vectors :math:`W`
       if there exists :math:`Y \in W` with :math:`X \leq Y`.

    EXAMPLES:

    First, we consider a list consisting of only one sign vector::

        sage: from sign_vectors import *
        sage: W = [sign_vector("+-0")]
        sage: W
        [(+-0)]
        sage: lower_closure(W)
        {(000), (+00), (0-0), (+-0)}

    Now, we consider a list of three sign vectors::

        sage: W = [sign_vector("++-"), sign_vector("-00"), sign_vector("0--")]
        sage: W
        [(++-), (-00), (0--)]
        sage: lower_closure(W)
        {(000), (-00), (00-), (0+0), (0+-), (+00), (+0-), (++0), (++-), (0-0), (0--)}

    TESTS::

        sage: lower_closure([])
        set()
    """
    if not iterable:
        return set()

    for _ in iterable:
        length = _.length()
        break

    max_support_length = 0
    same_support_list = [{zero_sign_vector(length)}]

    for sv in iterable:
        support_length = len(sv.support())

        while support_length > max_support_length:
            same_support_list.append(set())
            max_support_length += 1

        same_support_list[support_length].add(sv)

    for i in range(max_support_length, 1, -1):
        for sv in same_support_list[i]:
            for s in sv.support():
                same_support_list[i - 1].add(sv.set_to_zero([s]))

    return set().union(*same_support_list)


def upper_closure(iterable: set[SignVector]) -> set[SignVector]:
    r"""
    Compute the upper closure of given sign vectors.

    INPUT:

    - ``iterable`` -- an iterable of sign vectors

    OUTPUT:
    Return the upper closure of ``iterable`` as a set of sign vectors.

    .. NOTE::

       The sign vector :math:`X` is in the upper closure
       of a set of sign vectors :math:`W`
       if there exists :math:`Y \in W` with :math:`Y \leq X`.

    EXAMPLES:

    First, we consider a list consisting of only one sign vector::

        sage: from sign_vectors import *
        sage: W = [sign_vector("+-0")]
        sage: W
        [(+-0)]
        sage: upper_closure(W)
        {(+-0), (+--), (+-+)}

    Now, we consider a list of three sign vectors::

        sage: W = [sign_vector("++-"), sign_vector("-00"), sign_vector("0--")]
        sage: W
        [(++-), (-00), (0--)]
        sage: upper_closure(W)
        {(-00), (---), (++-), (-+0), (--+), (-++), (--0), (0--), (-0-), (+--), (-+-), (-0+)}

    TESTS::

        sage: upper_closure([])
        set()
    """
    if not iterable:
        return set()

    for _ in iterable:
        length = _.length()
        break

    min_support_length = length
    same_support_list = [set()]

    for sv in iterable:
        support_length = len(sv.support())

        while support_length < min_support_length:
            same_support_list.append(set())
            min_support_length -= 1

        same_support_list[length-support_length].add(sv)

    for i in range(length - min_support_length, 0, -1):
        for sv in same_support_list[i]:
            for s in sv.zero_support():
                same_support_list[i - 1].add(sv.set_to_plus([s]))
                same_support_list[i - 1].add(sv.set_to_minus([s]))

    return set().union(*same_support_list)


def total_closure(iterable: set[SignVector]) -> set[SignVector]:
    r"""
    Compute the total closure of given sign vectors.

    INPUT:

    - ``iterable`` -- an iterable of sign vectors

    OUTPUT:
    Return the total closure of ``iterable`` as a set of sign vectors.

    .. NOTE::

        The total closure is the union of the lower and upper closure.

    .. SEEALSO::

        - :func:`lower_closure`
        - :func:`upper_closure`

    EXAMPLES:

    First, we consider a list consisting of only one sign vector::

        sage: from sign_vectors import *
        sage: W = [sign_vector("+-0")]
        sage: W
        [(+-0)]
        sage: total_closure(W)
        {(000), (0-0), (+00), (+-0), (+--), (+-+)}

    Now, we consider a list of three sign vectors::

        sage: W = [sign_vector("++-"), sign_vector("-00"), sign_vector("0--")]
        sage: W
        [(++-), (-00), (0--)]
        sage: total_closure(W)
        {(000),
         (-00),
         (00-),
         (---),
         (0+-),
         (++-),
         (-+0),
         (0-0),
         (--+),
         (-++),
         (-0-),
         (+00),
         (+--),
         (-+-),
         (-0+),
         (--0),
         (0+0),
         (+0-),
         (++0),
         (0--)}
    """
    return lower_closure(iterable).union(upper_closure(iterable))


def _orthogonal_complement(iterable: set[SignVector]) -> set[PartialSignVector]:
    r"""
    Compute the orthogonal complement of given sign vectors.

    INPUT:

    - ``iterable`` -- an iterable of sign vectors

    OUTPUT:
    Return the orthogonal complement of ``iterable`` as a set of partial sign vectors.

    EXAMPLES:

    We consider a list consisting of only one sign vector::

        sage: from sign_vectors import *
        sage: from sign_vectors.partial_sign_vectors import ExtendedSignVector
        sage: from sign_vectors.functions import _orthogonal_complement
        sage: W = ExtendedSignVector.from_sign_vector(sign_vector("+-0"))
        sage: W
        (+-0)
        sage: _orthogonal_complement([W])
        {(00*), (++*), (--*)}
        sage: W.orthogonal_complement()
        [(00*), (++*), (--*)]

    Now, we consider a list of three sign vectors::

        sage: W = [sign_vector("++-"), sign_vector("-00"), sign_vector("0--")]
        sage: W
        [(++-), (-00), (0--)]
        sage: _orthogonal_complement(W)
        {(000)}
        sage: W = [sign_vector("++-0"), sign_vector("+++0"), sign_vector("++00")]
        sage: W
        [(++-0), (+++0), (++00)]
        sage: _orthogonal_complement(W)
        {(-+**), (+-**), (000*)}
    """
    iterable = [ExtendedSignVector.from_sign_vector(X) for X in iterable]
    res = set(iterable.pop().orthogonal_complement())
    temp = set()

    for X in iterable:
        for Y in res:
            temp.update(X.orthogonal_complement(Y))
        res = temp.copy()
        temp = set()

    return res


def orthogonal_complement(iterable: set[SignVector]) -> set[SignVector]:
    r"""
    Compute the orthogonal complement of given sign vectors.

    INPUT:

    - ``iterable`` -- an iterable of sign vectors

    OUTPUT:
    Return the orthogonal complement of ``iterable`` as a set of sign vectors.

    EXAMPLES:

    We consider a list consisting of only one sign vector::

        sage: from sign_vectors import *
        sage: X = sign_vector("+-0")
        sage: X
        (+-0)
        sage: orthogonal_complement([X])
        {(000), (---), (00+), (00-), (++0), (++-), (--0), (--+), (+++)}

    Now, we consider a list of three sign vectors::

        sage: W = [sign_vector("++-"), sign_vector("-00"), sign_vector("0--")]
        sage: W
        [(++-), (-00), (0--)]
        sage: orthogonal_complement(W)
        {(000)}
        sage: W = [sign_vector("++-0"), sign_vector("+++0"), sign_vector("++00")]
        sage: W
        [(++-0), (+++0), (++00)]
        sage: orthogonal_complement(W)
        {(0000),
         (-+-+),
         (+-00),
         (-+00),
         (-++0),
         (000+),
         (-+++),
         (000-),
         (+---),
         (+-0+),
         (-+--),
         (+-+0),
         (+-+-),
         (+-++),
         (+--0),
         (-+-0),
         (+--+),
         (-+0+),
         (-+0-),
         (+-0-),
         (-++-)}
    """
    return set.union(*(psv.unpack() for psv in _orthogonal_complement(iterable)))


def contraction(iterable: set[SignVector], indices: list[int]) -> set[SignVector]:
    r"""
    Return all sign vectors that are zero on given components.

    INPUT:

    - ``iterable`` -- an iterable of sign vectors
    - ``indices`` -- a list of indices.

    OUTPUT:

    A set of these sign vectors, with the entries in ``indices`` removed.

    EXAMPLES::

        sage: from sign_vectors import *
        sage: W = [sign_vector("++0"), sign_vector("-00"), sign_vector("00+")]
        sage: W
        [(++0), (-00), (00+)]

    We consider the contraction for different indices::

        sage: contraction(W, [0])
        {(0+)}
        sage: contraction(W, [1])
        {(-0), (0+)}
        sage: contraction(W, [2])
        {(-0), (++)}

    The second sign vector has zeros at positions ``1`` and ``2``::

        sage: contraction(W, [1, 2])
        {(-)}
    """
    return set(X.delete_components(indices) for X in iterable if not any(e in indices for e in X.support()))


def deletion(iterable: set[SignVector], indices: list[int]) -> set[SignVector]:
    r"""
    Remove given components from an iterable of sign vectors

    INPUT:

    - ``iterable`` -- an iterable of sign vectors
    - ``indices`` -- a list of indices

    EXAMPLES::

        sage: from sign_vectors import *
        sage: W = [sign_vector("++0"), sign_vector("00-"), sign_vector("+00")]
        sage: W
        [(++0), (00-), (+00)]
        sage: deletion(W, [0])
        {(00), (+0), (0-)}

    Duplicate sign vectors are removed if they would occur::

        sage: deletion(W, [1])
        {(+0), (0-)}
        sage: deletion(W, [1, 2])
        {(0), (+)}
    """
    return set(X.delete_components(indices) for X in iterable)


def plot_sign_vectors(iterable: set[SignVector], vertex_size: int = 600, figsize: int = None, aspect_ratio=None):
    r"""
    Plot the Hasse Diagram of sign vectors using the conformal relation.

    INPUT:

    - ``iterable`` -- an iterable of sign vectors
    - ``vertex_size`` -- the size of the vertices in the plot (default: 600)
    - ``figsize`` -- the size of the figure (default: None)
    - ``aspect_ratio`` -- the aspect ratio of the plot (default: None)

    EXAMPLES::

        sage: from sign_vectors import *
        sage: W = [sign_vector("++0"), sign_vector("+00"), sign_vector("0-0"), sign_vector("000")]
        sage: plot_sign_vectors(W)  # needs sage.plot
    """
    _show_poset(Poset((iterable, lambda X, Y: X.conforms(Y))), vertex_size, figsize, aspect_ratio)
