#!/usr/bin/env python3
"""1D heat equation solver using finite differences."""
import sys

def solve_heat_1d(length, n_points, alpha, dt, steps, initial_temp, left_bc=0, right_bc=0):
    dx = length / (n_points - 1)
    r = alpha * dt / dx**2
    if r > 0.5: dt = 0.4 * dx**2 / alpha; r = alpha * dt / dx**2
    T = list(initial_temp) if callable(initial_temp) is False else [initial_temp(i * dx) for i in range(n_points)]
    T[0], T[-1] = left_bc, right_bc
    history = [list(T)]
    for _ in range(steps):
        T_new = list(T)
        for i in range(1, n_points - 1):
            T_new[i] = T[i] + r * (T[i+1] - 2*T[i] + T[i-1])
        T_new[0], T_new[-1] = left_bc, right_bc
        T = T_new; history.append(list(T))
    return history

def steady_state_1d(length, n_points, left_bc, right_bc):
    dx = length / (n_points - 1)
    return [left_bc + (right_bc - left_bc) * i * dx / length for i in range(n_points)]

def main():
    if len(sys.argv) < 2: print("Usage: heat_transfer.py <demo|test>"); return
    if sys.argv[1] == "test":
        n = 21
        initial = [100 if 8 <= i <= 12 else 0 for i in range(n)]
        history = solve_heat_1d(1.0, n, 0.01, 0.001, 5000, initial, 0, 0)
        assert len(history) == 5001
        assert history[0][10] == 100  # initial hot spot
        assert history[-1][10] < 50  # cooled down significantly
        assert history[-1][0] == 0; assert history[-1][-1] == 0  # BCs held
        # Steady state
        ss = steady_state_1d(1.0, 11, 100, 0)
        assert abs(ss[0] - 100) < 0.01; assert abs(ss[-1] - 0) < 0.01
        assert abs(ss[5] - 50) < 0.01  # linear interpolation
        # Uniform initial = stays uniform (with matching BCs)
        h2 = solve_heat_1d(1.0, 11, 0.01, 0.001, 100, [50]*11, 50, 50)
        assert all(abs(t - 50) < 0.01 for t in h2[-1])
        print("All tests passed!")
    else:
        initial = [100 if 4 <= i <= 6 else 0 for i in range(11)]
        h = solve_heat_1d(1.0, 11, 0.01, 0.001, 2000, initial, 0, 0)
        print(f"Initial: {h[0]}"); print(f"Final:   {[f'{t:.1f}' for t in h[-1]]}")

if __name__ == "__main__": main()
