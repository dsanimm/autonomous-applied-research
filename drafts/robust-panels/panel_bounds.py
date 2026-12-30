"""Finite controls for the sharp cost bound on repeated forest panels.

Run with ordinary Python 3. No third-party dependencies. All costs are integers.
"""
from functools import lru_cache
from itertools import combinations, product


def all_trees(n):
    """Decode every labelled tree on vertices 0,...,n-1 from its Pruefer word."""
    for code in product(range(n), repeat=n - 2):
        edges = []
        remaining = set(range(n))
        for i, u in enumerate(code):
            v = min(remaining.difference(code[i:]))
            edges.append((v, u))
            remaining.remove(v)
        yield edges + [tuple(sorted(remaining))]


def cover_costs(edges, prices, b, limit):
    """Optimize directly over legal panels. Never use the endpoint split formula."""
    offers = {}
    for v, price in enumerate(prices):
        incident = [i for i, pair in enumerate(edges) if v in pair]
        width = b if isinstance(b, int) else b[v]
        for size in range(1, min(len(incident), width) + 1):
            for panel in combinations(incident, size):
                offers[panel] = min(price, offers.get(panel, price))
    choices = [[(panel, cost) for panel, cost in offers.items() if i in panel]
               for i in range(len(edges))]

    @lru_cache(None)
    def solve(remaining):
        i = next((i for i, r in enumerate(remaining) if r), None)
        if i is None:
            return 0
        # Some panel in any completion pays one unit on this edge. Take it first.
        best = float("inf")
        for panel, cost in choices[i]:
            new = list(remaining)
            for j in panel:
                if new[j]:
                    new[j] -= 1
            best = min(best, cost + solve(tuple(new)))
        return best

    result = [solve((d,) * len(edges)) for d in range(1, limit + 1)]
    solve.cache_clear()
    return result


def check_forest_costs():
    trees = cases = strict = 0
    for n in range(2, 6):
        prices = [2 + i % 3 for i in range(n)]
        for edges in all_trees(n):
            trees += 1
            for b in range(1, 5):
                costs = cover_costs(edges, prices, b, 6)
                for d, cost in enumerate(costs, 1):
                    length = d + (d + b - 1) // b
                    assert length * costs[0] <= 2 * cost <= 2 * d * costs[0]
                    strict += cost < d * costs[0]
                    cases += 1
    print("labelled trees", trees, "cost checks", cases, "strict savings", strict)

    mixed = 0
    for n in range(2, 5):
        for edges in all_trees(n):
            degree = [sum(i in edge for edge in edges) for i in range(n)]
            for widths in product(range(1, 4), repeat=n):
                cap = max(min(a, b) for a, b in zip(degree, widths))
                costs = cover_costs(edges, [1 + i % 2 for i in range(n)], widths, 4)
                for d, cost in enumerate(costs, 1):
                    assert (d + (d + cap - 1) // cap) * costs[0] <= 2*cost <= 2*d*costs[0]
                    mixed += 1
    print("vertex-specific width checks", mixed)

    for b in range(1, 6):
        edges = [(0, i) for i in range(1, b + 2)]
        costs = cover_costs(edges, [1] * (b + 2), b, 5)
        assert costs == [d + (d + b - 1) // b for d in range(1, 6)]
        print("sharp star", b, costs)

    edges = [(1, 0), (2, 1), (3, 1), (4, 2), (5, 0),
             (6, 0), (7, 5), (8, 5), (9, 0)]
    costs = cover_costs(edges, [6, 3, 4, 3, 1, 3, 1, 3, 3, 4], 2, 3)
    assert costs == [17, 30, 46]
    print("strict subadditivity", costs)

    complete = list(combinations(range(4), 2))
    costs = cover_costs(complete, [1] * 4, 3, 2)
    assert costs == [3, 4] and 3 * costs[0] > 2 * costs[1]
    print("outside forest class, K4", costs)


def check_layer_cuts():
    """Maximize twice the demand for each subset size and local load budget."""
    count = 0
    for b in range(2, 8):
        for d in range(2, 13):
            c = (d + b - 1) // b
            length, gap = d + c, d - c
            demand = [min(4*x, max(length, 4*x - 2*gap)) for x in range(d + 1)]
            assert all(demand[x] + demand[d-x] == 2*length for x in range(d + 1))
            for y in range((10*d + b - 1) // b + 1):
                m, h = divmod(2*y, length)
                # dp[j] gives the maximum total with sum of counts at most j.
                dp = [0] * (b*y + 1)
                for s in range(1, 11):
                    dp = [max(dp[j-x] + demand[x] for x in range(min(j, y, d) + 1))
                          for j in range(b*y + 1)]
                    rhs = 2*((length-h)*min(s, b*m) + h*min(s, b*(m+1)))
                    assert dp[-1] <= rhs, (b, d, y, s)
                    count += 1
    print("local layer cut checks", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O or -OO so the checks are active.")
    check_forest_costs()
    check_layer_cuts()
