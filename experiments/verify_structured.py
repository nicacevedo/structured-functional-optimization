"""Synthetic float64 sanity checks, not numerical certificates or benchmarks.
Run: OPENBLAS_NUM_THREADS=1 python experiments/verify_structured.py
Dependency: NumPy. No private data.
"""
import numpy as np


def main():
    rng = np.random.default_rng(72)
    max_state = max_gain = 0.0
    group_fail = stale_fail = count = 0
    for run in range(300):
        n, q = 48, 1 + run % 6
        D = np.exp(rng.normal(size=n))
        U = rng.normal(size=(n, q)) * 10 ** rng.uniform(-1, 1)
        g = rng.normal(size=n)
        H = np.diag(D) + U @ U.T
        B = np.eye(6)[np.repeat(np.arange(6), 8)]
        S = B.T @ (D[:, None] * B)
        V = B.T @ U
        K = np.eye(q) + V.T @ np.linalg.solve(S, V)
        M = np.linalg.solve(K, np.eye(q))
        w = -np.linalg.solve(B.T @ H @ B, B.T @ g)
        t = U.T @ B @ w

        def contrast(idx, k):
            v = np.zeros(n)
            l, r = idx[:k], idx[k:]
            v[l], v[r] = 1 / D[l].sum(), -1 / D[r].sum()
            return v / np.sqrt(v @ (D * v))

        z = contrast(np.arange(8), 3)
        a, b = U.T @ z, z @ g
        K2 = K + np.outer(a, a)
        M2 = np.linalg.solve(K2, np.eye(q))
        t2 = t - M2 @ a * (b + a @ t)
        B2 = np.column_stack((B, z))
        w2 = -np.linalg.solve(B2.T @ H @ B2, B2.T @ g)
        max_state = max(max_state, np.linalg.norm(t2 - U.T @ B2 @ w2) / max(1, np.linalg.norm(t2)))
        old_value = 0.5 * (B2.T @ g) @ w2
        for leaf in range(1, 6):
            C = np.column_stack([contrast(np.arange(8 * leaf, 8 * (leaf + 1)), j) for j in range(1, 8)])
            A, bs = C.T @ U, C.T @ g
            gain = (bs + A @ t2) ** 2 / (2 * (1 + np.einsum('ij,jk,ik->i', A, M2, A)))
            for v, val in zip(C.T, gain):
                X = np.column_stack((B2, v))
                gx = X.T @ g
                exact = old_value + 0.5 * gx @ np.linalg.solve(X.T @ H @ X, gx)
                max_gain = max(max_gain, abs(exact - val) / max(1, abs(exact)))
            Z = np.column_stack((bs, A))
            center = Z.mean(axis=0)
            R = np.max(np.linalg.norm(Z - center, axis=1))
            L = np.linalg.cholesky(M2)
            num = abs(center @ np.r_[1, t2]) + R * np.linalg.norm(np.r_[1, t2])
            low = max(0, np.linalg.norm(L.T @ center[1:]) - R * np.linalg.norm(L, 2))
            bound = num * num / (2 * (1 + low * low))
            group_fail += int(gain.max() > bound + 1e-9)
            old = (bs + A @ t) ** 2 / (2 * (1 + np.einsum('ij,jk,ik->i', A, M, A)))
            theta = a @ M @ a
            R2 = np.linalg.norm(A, axis=1).max()
            drift = (np.sqrt(1 + theta) * np.sqrt(2 * old.max()) + R2 * np.linalg.norm(t2 - t)) ** 2 / 2
            stale_fail += int(gain.max() > drift + 1e-9)
            count += len(gain)
    print(f'NumPy {np.__version__}; 300 partitions; {count} candidate gains')
    print(f'maximum scaled state error: {max_state:.6g}; gain error: {max_gain:.6g}')
    print(f'group violations: {group_fail}; stale violations: {stale_fail} (1500 groups each)')
    assert group_fail == stale_fail == 0 and max_state < 1e-8 and max_gain < 1e-8


if __name__ == '__main__':
    main()
