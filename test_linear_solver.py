from sympy import Matrix

def solveLinSys(A, b):

    A = Matrix(A)
    b = Matrix(b)

    Ab_rref, _ = A.row_join(b).rref()
    n = A.cols

# no sol
    for i in range(Ab_rref.rows):
        if all(Ab_rref[i, j] == 0 for j in range(n)) and Ab_rref[i, n] != 0:
            return []


    sol = [0] * n
    for i in range(Ab_rref.rows):
        for j in range(n):
            if Ab_rref[i, j] == 1:
                sol[j] = Ab_rref[i, n]
                break
    바시스 = [list(v) for v in A.nullspace()]

    print("sol: ", sol)
    print("Ab_rref: ", Ab_rref)
    print("null: ", A.nullspace())
    print("basis; ", 바시스)

# one sol
    if not 바시스:
        return [sol, []]

# 무한
    return [sol, 바시스]


# Test cases
def verify_solution(A, b, result):
    """Verify if the result is correct for Ax = b"""
    A = Matrix(A)
    b = Matrix(b)

    if result == []:
        # No solution case - verify system is inconsistent
        Ab_rref, _ = A.row_join(b).rref()
        n = A.cols
        for i in range(Ab_rref.rows):
            if all(Ab_rref[i, j] == 0 for j in range(n)) and Ab_rref[i, n] != 0:
                return True, "No solution - inconsistent system (correct)"
        return False, "Claimed no solution but system is consistent"

    particular_sol = Matrix(result[0])
    nullspace_basis = result[1]

    # Check if particular solution satisfies Ax = b
    if A * particular_sol != b:
        return False, f"Particular solution doesn't satisfy Ax=b: A*x = {A*particular_sol}, b = {b}"

    # Check if nullspace basis vectors are in the nullspace
    for vec in nullspace_basis:
        vec_matrix = Matrix(vec)
        if A * vec_matrix != Matrix([0]*A.rows):
            return False, f"Basis vector {vec} is not in nullspace: A*v = {A*vec_matrix}"

    # Check if nullspace basis is linearly independent
    if nullspace_basis:
        basis_matrix = Matrix(nullspace_basis).T
        rank = basis_matrix.rank()
        if rank != len(nullspace_basis):
            return False, f"Nullspace basis is not linearly independent"

    # Check if nullspace dimension is correct
    expected_nullspace_dim = A.cols - A.rank()
    actual_nullspace_dim = len(nullspace_basis)
    if expected_nullspace_dim != actual_nullspace_dim:
        return False, f"Nullspace dimension incorrect: expected {expected_nullspace_dim}, got {actual_nullspace_dim}"

    return True, "Solution verified correct"


def run_tests():
    print("="*80)
    print("TEST 1: Unique solution (2x2 invertible system)")
    print("="*80)
    A1 = [[2, 1], [1, 3]]
    b1 = [5, 7]
    print(f"A = {A1}")
    print(f"b = {b1}")
    print(f"Expected: x = [1, 3] (unique solution)")
    result1 = solveLinSys(A1, b1)
    print(f"Result: {result1}")
    is_correct, msg = verify_solution(A1, b1, result1)
    print(f"Verification: {msg}\n")

    print("="*80)
    print("TEST 2: Infinitely many solutions (underdetermined system)")
    print("="*80)
    A2 = [[1, 2, 3], [2, 4, 6]]
    b2 = [6, 12]
    print(f"A = {A2}")
    print(f"b = {b2}")
    print(f"Expected: Infinitely many solutions (rank 1, nullspace dim 2)")
    result2 = solveLinSys(A2, b2)
    print(f"Result: {result2}")
    is_correct, msg = verify_solution(A2, b2, result2)
    print(f"Verification: {msg}\n")

    print("="*80)
    print("TEST 3: No solution (inconsistent system)")
    print("="*80)
    A3 = [[1, 2], [2, 4]]
    b3 = [3, 5]
    print(f"A = {A3}")
    print(f"b = {b3}")
    print(f"Expected: No solution (inconsistent)")
    result3 = solveLinSys(A3, b3)
    print(f"Result: {result3}")
    is_correct, msg = verify_solution(A3, b3, result3)
    print(f"Verification: {msg}\n")

    print("="*80)
    print("TEST 4: Unique solution (3x3 system)")
    print("="*80)
    A4 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    b4 = [1, 2, 3]
    print(f"A = {A4}")
    print(f"b = {b4}")
    print(f"Expected: x = [1, 2, 3] (unique solution)")
    result4 = solveLinSys(A4, b4)
    print(f"Result: {result4}")
    is_correct, msg = verify_solution(A4, b4, result4)
    print(f"Verification: {msg}\n")

    print("="*80)
    print("TEST 5: Infinitely many solutions (3x4 system with free variables)")
    print("="*80)
    A5 = [[1, 2, 0, 1], [0, 0, 1, 2], [0, 0, 0, 0]]
    b5 = [3, 5, 0]
    print(f"A = {A5}")
    print(f"b = {b5}")
    print(f"Expected: Infinitely many solutions (2 free variables)")
    result5 = solveLinSys(A5, b5)
    print(f"Result: {result5}")
    is_correct, msg = verify_solution(A5, b5, result5)
    print(f"Verification: {msg}\n")

    print("="*80)
    print("TEST 6: Larger system with unique solution")
    print("="*80)
    A6 = [[2, -1, 0], [0, 2, -1], [0, 0, 2]]
    b6 = [1, 0, 2]
    print(f"A = {A6}")
    print(f"b = {b6}")
    print(f"Expected: Unique solution")
    result6 = solveLinSys(A6, b6)
    print(f"Result: {result6}")
    is_correct, msg = verify_solution(A6, b6, result6)
    print(f"Verification: {msg}\n")


if __name__ == "__main__":
    run_tests()
