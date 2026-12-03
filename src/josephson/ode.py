"""Solvers from Exercise 1."""

import numpy as np


def runge_kutta_32(f, x0, x_end, y0, h0, tol, alpha=0.8, max_steps=10000):
    if not (x0 <= x_end and h0 > 0 and tol > 0 and 0 < alpha <= 1 and max_steps >= 2):
        raise ValueError("Invalid interval, step size, tolerance, safety factor or step budget")
    x_arr = np.empty(max_steps)                 #defining our arrays
    y_arr = np.empty((max_steps, y0.size))
    h_arr = np.empty(max_steps)

    x_arr[0] = x0
    y_arr[0] = y0

    x = x0
    y = y0
    h = h0
    step = 0  # current step index
    iter_counter = 0  # total number of iterations

    while x < x_end and step < max_steps - 1:
        iter_counter += 1
        h = min(h, x_end - x)  # prevent overshooting the endpoint

        if iter_counter > max_steps or x + h == x:
            raise RuntimeError("RK3(2) could not reach the endpoint within the step budget")

        # Compute k1, k2, k3 for RK3(2)
        k1 = f(x, y)
        k2 = f(x + 0.5 * h, y + 0.5 * h * k1)
        k3 = f(x + 0.75 * h, y + 0.75 * h * k2)

        # Third-order estimate
        y_next = y + h * (2 * k1 + 3 * k2 + 4 * k3) / 9.0

        # Compute k4 and the embedded second-order estimate
        k4 = f(x + h, y_next)
        z_next = y + h * (7 * k1 + 6 * k2 + 8 * k3 + 3 * k4) / 24.0

        # Estimate the local error
        error = np.linalg.norm(y_next - z_next)

        # Accept the step if error is below tolerance
        if error < tol:
            x += h
            y = y_next
            step += 1
            x_arr[step] = x
            y_arr[step] = y
            h_arr[step - 1] = h  # record the accepted step size

        # Adjust step size for next iteration (protect against division by zero)
        if error == 0:
            h = h
        else:
            h = alpha * h * (tol / error)**(1/3)

    if x < x_end:
        raise RuntimeError("RK3(2) exhausted its step budget before reaching the endpoint")

    # Slice the preallocated arrays to the number of steps taken
    x_vals = x_arr[:step + 1]
    y_vals = y_arr[:step + 1]
    h_vals = h_arr[:step]
    return x_vals, y_vals, h_vals, iter_counter


def secant_method(g,z,z0,tol):
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError("tol must be positive")
    g0, gz = g(z0), g(z)
    for _ in range(100):
        if not np.isfinite(g0) or not np.isfinite(gz):
            raise RuntimeError("Nonfinite secant residual")
        if abs(gz) <= tol:
            return z
        if abs(g0) <= tol:
            return z0
        if gz == g0:
            raise RuntimeError("Zero secant slope before convergence")
        temp = z
        z = (z0 * gz - z * g0)/(gz-g0)
        z0, g0 = temp, gz
        gz = g(z)
    if abs(gz) <= tol:
        return z
    raise RuntimeError("Secant method failed to converge")
