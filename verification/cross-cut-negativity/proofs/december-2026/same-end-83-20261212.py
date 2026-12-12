"""Sharp same-end two-arm bound, using exact arithmetic in Z[sqrt(3)].

Run with Python 3.10+ and assertions enabled. All proof details are in
same-end-83-20261212.md. No external packages or data files are needed.
"""
from functools import cmp_to_key
from math import comb, factorial


N = 16
INDICES = range(N + 1)


def sign(a, b):
    """Sign of a + b*sqrt(3), for integer a,b."""
    if a == b == 0:
        return 0
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    return 1 if (a*a > 3*b*b) == (a > 0) else -1


def multiply(x, y):
    a, b = x
    c, d = y
    return a*c + 3*b*d, a*d + b*c


def determinant(real, radical):
    """Bareiss elimination, checking both coordinates of every division."""
    parity = 1
    x, y = 1, 0
    for k in range(N-1):
        if real[k][k] == radical[k][k] == 0:
            i = next((i for i in range(k+1, N)
                      if real[i][k] or radical[i][k]), None)
            if i is None:
                return 0, 0
            for mat in (real, radical):
                mat[k], mat[i] = mat[i], mat[k]
            parity = -parity
        pivot_r, pivot_s = real[k], radical[k]
        a, b = pivot_r[k], pivot_s[k]
        norm = x*x - 3*y*y
        assert norm != 0
        for i in range(k+1, N):
            row_r, row_s = real[i], radical[i]
            c, d = row_r[k], row_s[k]
            for j in range(k+1, N):
                # pivot*entry - left*top, then divide by x+y*sqrt(3).
                m = a*row_r[j] + 3*b*row_s[j] - c*pivot_r[j] - 3*d*pivot_s[j]
                n = a*row_s[j] + b*row_r[j] - c*pivot_s[j] - d*pivot_r[j]
                row_r[j], rem1 = divmod(m*x - 3*n*y, norm)
                row_s[j], rem2 = divmod(n*x - m*y, norm)
                assert rem1 == rem2 == 0
        x, y = a, b
    return parity*real[-1][-1], parity*radical[-1][-1]


def sample(s, t, u):
    """Evaluate the polynomial determinant at arbitrary integer nodes.

    Order the qubits a,b,c,d from the high to the low bit. The real part
    is 4(I-P_ab). The radical part is the negative sum of the two witnesses
    after the diagonal similarity described in Section 2 of the note.
    """
    real = [[0]*N for _ in range(N)]
    radical = [[0]*N for _ in range(N)]
    X = [[1-u, u], [1-u, u]]
    Y = [[u, -u], [u-1, 1-u]]
    Z = [[-1, 1], [-1, 1]]
    W = [[-u*(1-u), -u*u], [(1-u)**2, u*(1-u)]]
    for i in range(N):
        real[i][i] = 4
        if i >> 2 in (0, 3):
            real[i][i] -= 2
            real[i][i ^ 12] -= 2

        # -V_ac
        row = i >> 3
        weight = 1+s if row == 0 else 1-s
        if row != ((i >> 1) & 1):
            radical[i][i] += weight
        else:
            radical[i][i ^ 10] -= weight

        # -W_ad. The final bit indexes the blocks on d.
        for col in (0, 1):
            j = (i % 8) + 8*col
            if i & 1:
                radical[i][j] += (1+t)*X[row][col]
                radical[i][j-1] -= (1-t)*W[row][col]
            else:
                radical[i][j] += (1-t)*Y[row][col]
                radical[i][j+1] -= (1+t)*Z[row][col]
    return determinant(real, radical)


def interpolation_matrix():
    """Integer matrix from samples at 0..16 to (16!)^2 times Bernstein."""
    columns = []
    for i in INDICES:
        # Lagrange numerator product of ((1-j)*x - j*(1-x)), j != i.
        p = [(-1)**(N-i)*comb(N, i)]
        for j in INDICES:
            if i != j:
                p = [(1-j)*x - j*y for x, y in zip([0]+p, p+[0])]
        columns.append([c*factorial(k)*factorial(N-k) for k, c in enumerate(p)])
    return list(zip(*columns))


def apply_first(tensor, matrix):
    """Apply a linear map to the first index and cycle that index to last."""
    return [[[sum(x*y for x, y in zip(line, coeffs)) for line in matrix]
             for coeffs in zip(*part)] for part in zip(*tensor)]


def halves(tensor):
    """de Casteljau at 1/2 on the first axis. Cycle indices, scale by 2^16."""
    left, right = [], []
    for part in zip(*tensor):
        low, high = [], []
        for line in zip(*part):
            a, b = [], []
            for k in INDICES:
                a.append(line[0] << (N-k))
                b.append(line[-1] << (N-k))
                line = [x+y for x, y in zip(line, line[1:])]
            low.append(a)
            high.append(b[::-1])
        left.append(low)
        right.append(high)
    return left, right


def quadrants(tensor):
    # Split s then t. Restore index order (s,t,u) from (u,s,t).
    for half in halves(tensor):
        for quarter in halves(half):
            yield [list(zip(*part)) for part in zip(*quarter)]


def derivative(matrix, axis):
    if axis == 0:
        return [[(len(matrix)-1)*(x-y) for x, y in zip(a, b)]
                for a, b in zip(matrix[1:], matrix)]
    return [[(len(row)-1)*(x-y) for x, y in zip(row[1:], row)]
            for row in matrix]


def basis_at_center(n):
    """Bernstein basis at 4/sqrt(3)-2, all multiplied by 3^n."""
    def power(x, k):
        out = (1, 0)
        for _ in range(k):
            out = multiply(out, x)
        return out
    return [tuple(comb(n, i)*t for t in
                  multiply(power((-6, 4), i), power((9, -4), n-i)))
            for i in range(n+1)]


def center_value(real, radical):
    x = basis_at_center(len(real)-1)
    y = basis_at_center(len(real[0])-1)
    terms = [multiply((real[i][j], radical[i][j]), multiply(a, b))
             for i, a in enumerate(x) for j, b in enumerate(y)]
    return tuple(sum(col) for col in zip(*terms))


def pairs(real, radical):
    return [z for r, s in zip(real, radical) for z in zip(r, s)]


def check_zero_face(real, radical):
    """Prove nonnegativity of the u=0 face on [1/2,3/4]^2."""
    assert sign(-6, 4) > 0 and sign(9, -4) > 0
    assert center_value(real, radical) == (0, 0)
    diagonals = []
    for axis in (0, 1):
        r, s = derivative(real, axis), derivative(radical, axis)
        assert center_value(r, s) == (0, 0)
        diagonals.extend(pairs(derivative(r, axis), derivative(s, axis)))
    off_diagonal = pairs(derivative(derivative(real, 0), 1),
                         derivative(derivative(radical, 0), 1))
    compare = cmp_to_key(lambda x, y: sign(x[0]-y[0], x[1]-y[1]))
    a, b = min(diagonals, key=compare)
    assert sign(a, b) > 0
    assert all(sign(a-x, b-y) > 0 and sign(a+x, b+y) > 0
               for x, y in off_diagonal)


def check_cell(real, radical, depth=0, left=0, bottom=0):
    # Cell coordinates in s and t have denominator 2^depth; u spans [0,1].
    assert depth <= 2
    central = depth == 2 and left == bottom == 2
    corner = left == bottom == (1 << depth)-1
    positive = all(
        sign(x, y) > 0 or (corner and i == j == N and x == y == 0)
        for i, (a, b) in enumerate(zip(real, radical))
        for j, (c, d) in enumerate(zip(a, b))
        for k, (x, y) in enumerate(zip(c, d))
        if k > 0 or not central
    )
    if positive:
        if central:
            check_zero_face([[line[0] for line in row] for row in real],
                            [[line[0] for line in row] for row in radical])
        if corner:
            assert all(x == 0 for mat in (real, radical) for x in mat[N][N])
        return 1, depth, int(central)
    children = [check_cell(a, b, depth+1, 2*left+i//2, 2*bottom+i%2)
                for i, (a, b) in enumerate(zip(quadrants(real), quadrants(radical)))]
    return (sum(p[0] for p in children), max(p[1] for p in children),
            sum(p[2] for p in children))


def verify():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    values = [[[sample(s, t, u) for u in INDICES] for t in INDICES] for s in INDICES]
    matrix = interpolation_matrix()
    def coefficients(part):
        f = [[[v[part] for v in row] for row in plane] for plane in values]
        for _ in range(3):
            f = apply_first(f, matrix)
        return f
    result = check_cell(coefficients(0), coefficients(1))
    assert result == (7, 2, 1)
    print("PASS sharp same-end 4/sqrt(3):", (N+1)**3,
          "determinants, 7 boxes, depth 2, exceptional face checked")


if __name__ == "__main__":
    verify()
