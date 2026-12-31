# # Simplifying products of tensors
#
# Are ``R_{abcd} R_{abcd}`` and ``R_{abcd} R_{dcba}`` the same expression?
#
# In products of tensors, indices that appear twice are summed over. Their names do not matter, so
# the same expression can be written in many ways. The tensors themselves can have symmetries
# too, which gives even more ways. To compare two expressions we bring both into a standard form,
# the canonical form. The method is known from Butler and Portugal
# [Portugal1998, Manssur2002, MartinGarcia2008](@cite).
#
# We leave out the difference between upper and lower indices.
#
# ## The symmetries of a tensor
#
# The Riemann tensor ``R_{abcd}`` changes its sign if we exchange the first two indices, or the last
# two. It stays the same if we exchange the first pair with the second pair. We give these three
# rules to [`bsgs`](@ref), each as a permutation of the four positions with a sign. The function
# finds all symmetries that follow from them.

using GraphCombinations, DataFrames

rules = [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]
signs = [-1, -1, 1]
riemann = bsgs(4, rules; signs)
group_order(riemann)

# ## Bringing an expression into canonical form
#
# We write an expression as the string of its indices, so ``R_{abab}`` becomes `"abab"`.
# [`double_coset_canonicalize`](@ref) works with numbers instead of names. The two places where the
# first name appears get the numbers 1 and 2, those of the second name 3 and 4, and so on.
# [`PairSymmetry`](@ref) says that 1 and 2 form a pair, 3 and 4 form a pair, and that we can
# exchange the two members of a pair, or whole pairs.

function simplify(symmetries, indices)
    names = unique(indices)
    numbers = map(eachindex(indices)) do i
        pair = findfirst(==(indices[i]), names)
        is_first = findfirst(==(indices[i]), indices) == i
        return is_first ? 2 * pair - 1 : 2 * pair
    end
    pairs = PairSymmetry([(2i - 1, 2i) for i in eachindex(names)])
    canonical, sign = double_coset_canonicalize(symmetries, pairs, numbers)
    sign == 0 && return "0"
    return (sign == 1 ? "" : "-") *
           join(('a':'z')[(number + 1) ÷ 2] for number in canonical)
end

expressions = ["abab", "baba", "abba", "aabb"]
canonical = [simplify(riemann, e) for e in expressions]
DataFrame(; expression=expressions, canonical)

# The first two expressions are the same. The third one is the same up to a sign. The last one is
# zero: exchanging the first two indices changes the sign, but ``R_{aabb}`` stays what it is.
#
# ## Products of two tensors
#
# A product of two Riemann tensors has eight positions. The rules from above hold for the first
# four positions and for the last four. In addition we can exchange the two tensors, because
# they are equal.

first_tensor = [[rule; 5:8] for rule in rules]
second_tensor = [[1:4; rule .+ 4] for rule in rules]
exchange = [5, 6, 7, 8, 1, 2, 3, 4]

two_riemann = bsgs(8, [first_tensor; second_tensor; [exchange]]; signs=[signs; signs; 1])

expressions = ["abcdabcd", "abcddcba", "abcdbacd", "abcdacbd", "abcdadbc", "aabcbdcd"]
canonical = [simplify(two_riemann, e) for e in expressions]
DataFrame(; expression=expressions, canonical)

# This answers the question from the beginning: ``R_{abcd} R_{abcd}`` and ``R_{abcd} R_{dcba}`` are the
# same. The fourth and the fifth expression have a different canonical form, and the last one is
# zero.
#
# Note that we only used symmetries that relate two terms. The Riemann tensor also obeys the
# Bianchi identity ``R_{abcd} + R_{acdb} + R_{adbc} = 0``, which relates three terms. With this
# identity one can show that ``R_{abcd} R_{acbd} = \frac{1}{2} R_{abcd} R_{abcd}``. The canonical form
# does not know about such relations.
