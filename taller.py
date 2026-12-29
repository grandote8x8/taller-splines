import numpy as np
import matplotlib.pyplot as plt

# funcion splin natural

def spline_natural(xs, ys):
    """Coeficientes a, b, c, d del spline cúbico natural (algoritmo 3.4)."""
    n = len(xs) - 1
    a = np.array(ys, dtype=float)
    h = np.zeros(n)

    for i in range(n):
        h[i] = xs[i + 1] - xs[i]

    alpha = np.zeros(n)
    for i in range(1, n):
        alpha[i] = (3 / h[i]) * (a[i + 1] - a[i]) - (3 / h[i - 1]) * (a[i] - a[i - 1])

    l = np.ones(n)
    mu = np.zeros(n)
    z = np.zeros(n)
    for i in range(1, n):
        l[i] = 2 * (xs[i + 1] - xs[i - 1]) - h[i - 1] * mu[i - 1]
        mu[i] = h[i] / l[i]
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]

    b = np.zeros(n)
    c = np.zeros(n + 1)
    d = np.zeros(n)
    for j in range(n - 1, -1, -1):
        c[j] = z[j] - mu[j] * c[j + 1]
        b[j] = (a[j + 1] - a[j]) / h[j] - h[j] * (c[j + 1] + 2 * c[j]) / 3
        d[j] = (c[j + 1] - c[j]) / (3 * h[j])

    return a[:n], b, c[:n], d

# Funcion para evaluar

def evaluar_f(x):
    return x**3 - 5

# Funcion del taller anterior para evaluar el polinomio de Lagrange 

def lagrange(xs, ys, x):
    """Evalúa en x el polinomio de Lagrange que pasa por los puntos (xs[k], ys[k])."""
    n = len(xs)
    P = 0
    for k in range(n):
        L = 1
        for i in range(n):
            if i != k:
                L = L * (x - xs[i]) / (xs[k] - xs[i])
        P = P + ys[k] * L
    return P

# Funciones para el taller de splines cubicos

def evaluar_spline(xs, a, b, c, d, x):
    """Evalúa en x el spline con nodos xs y coeficientes a, b, c, d (arreglos)."""
    xs = np.array(xs)
    j = np.clip(np.searchsorted(xs, x) - 1, 0, len(a) - 1)   # tramo de cada x
    dx = x - xs[j]
    return a[j] + b[j]*dx + c[j]*dx**2 + d[j]*dx**3


def calcular_polinomio_tramo():
    for x in xs:
        sn.append(evaluar_spline(xs, a, b, c, d, x))

def calcular_derivadas(x):
    for i in range(len(xs)-1):
        sn_derivada.append(b[i] + 2*c[i]*(x-xs[i]) + 3*d[i]*(x-xs[i])**2)
        sn_segunda_derivada.append(2*c[i] + 6*d[i]*(x-xs[i]))

def verificar_tramos(x):
    misma_derivada = sn_derivada[i] == sn_derivada[i + 1]
    misma_segunda = sn_segunda_derivada[i] == sn_segunda_derivada[i + 1]
    punto = xs[i + 1]
    match (misma_derivada, misma_segunda):
        case (True, True):
            print(f"S sub {i} y S sub {i+1} tienen la misma derivada y segunda derivada en el punto {punto}")
        case (True, False):
            print(f"S sub {i} y S sub {i+1} tienen la misma derivada, pero NO la misma segunda derivada en {punto}")
        case (False, True):
            print(f"S sub {i} y S sub {i+1} NO tienen la misma derivada, pero sí la misma segunda derivada en {punto}")
        case (False, False):
            print(f"S sub {i} y S sub {i+1} no tienen ni la misma derivada ni la misma segunda derivada en {punto}")

xs = [0, 1, 2]
ys = [-5, -4, 3]
a = np.array([-5, -4])
b = np.array([-0.5, 4])
c = np.array([0, 4.5])
d = np.array([1.5, -1.5])

sn = []
sn_derivada = []
sn_segunda_derivada = []

# Parte B. Verificacion del ejercicio en clase
"""
print(f"Valor del spline en 1.5: {evaluar_spline(xs, a, b, c, d, 1.5)}")
calcular_polinomio_tramo()
print(f"Valores del spline en los nodos xs: {sn}")
"""
# Comparacion del Polinomio de Lagrange con el spline en los nodos xs

x = np.linspace(0, 2, 1001)

f_valores = evaluar_f(x)
s_valores = evaluar_spline(xs, a, b, c, d, x)
lagrange_values = lagrange(xs, ys, x)

x_evaluar = 0.5

print(f"P({x_evaluar}) = {lagrange(xs, ys, x_evaluar)}")
print(f"S({x_evaluar}) = {evaluar_spline(xs, a, b, c, d, x_evaluar)}")

error_spline = np.abs(f_valores - s_valores)
error_lagrange = np.abs(f_valores - lagrange_values)

print(f"Error máximo aproximado del spline en [0, 2]: {np.max(error_spline):.6f}")
print(f"Error máximo aproximado de Lagrange en [0, 2]: {np.max(error_lagrange):.6f}")

"""
--- Para grafica #1

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

axes[0].plot(x, f_valores, label="f(x) = x^3 - 5")
axes[0].plot(x, lagrange_values, label="Polinomio de Lagrange")
axes[0].plot(x, s_valores, label="Spline natural")
axes[0].scatter(xs, ys, color="black", label="Datos", zorder=3)
axes[0].set_title("(a) Función e interpolantes")
axes[0].set_xlabel("x")
axes[0].set_ylabel("y")
axes[0].legend()
axes[0].grid(True)

axes[1].plot(x, error_lagrange, label="|f(x) - P(x)|")
axes[1].plot(x, error_spline, label="|f(x) - S(x)|")
axes[1].set_title("(b) Errores absolutos")
axes[1].set_xlabel("x")
axes[1].set_ylabel("Error absoluto")
axes[1].legend()
axes[1].grid(True)

fig.tight_layout()
plt.show()
"""


# Verificacion con la funcion de spline_natural de los tres puntos

a_ver, b_ver, c_ver, d_ver = spline_natural([0, 1, 2], [-5, -4, 3])
print("Verificacion de los 3 puntos:")
print("a =", a_ver, "b =", b_ver, "c =", c_ver, "d =", d_ver)

xs = [-30, -16, -7, 6, 20]
ys = [17, 15, 10, 7, 12]
a, b, c, d = spline_natural(xs, ys)

print(f"\nc1 = {c[1]:.6f}, c2 = {c[2]:.6f}, c3 = {c[3]:.6f}")
print(f"S(0) = {evaluar_spline(xs, a, b, c, d, 0):.4f}")

# Conjunto de 721 datos 

def evaluar_g(x):
    return 1 / (1 + x**2)

x_eval = np.linspace(-5, 5, 1001)
f_eval = evaluar_g(x_eval)

print("\nErrores máximos para 1/(1 + x^2):")
for n in [12, 24]:
    xs_n = np.linspace(-5, 5, n + 1)
    ys_n = evaluar_g(xs_n)

    a_n, b_n, c_n, d_n = spline_natural(xs_n, ys_n)
    s_eval = evaluar_spline(xs_n, a_n, b_n, c_n, d_n, x_eval)
    p_eval = lagrange(xs_n, ys_n, x_eval)

    error_spline = np.abs(f_eval - s_eval)
    error_lagrange = np.abs(f_eval - p_eval)

    print(f"n = {n}: spline = {np.max(error_spline):.3g}, lagrange = {np.max(error_lagrange):.4g}")

def marea(t):
    return np.cos(2 * np.pi * t / 12.42) + 0.3 * np.cos(2 * np.pi * t / 12)

ts = np.arange(0, 721)
ys_marea = marea(ts)
t = np.linspace(0, 720, 43201)

a_m, b_m, c_m, d_m = spline_natural(ts, ys_marea)
s_marea = evaluar_spline(ts, a_m, b_m, c_m, d_m, t)
error = np.abs(marea(t) - s_marea)

m = (t >= 24) & (t <= 696)
print(f"\nError máximo en [0, 720]: {np.max(error):.3g} m")
print(f"Error máximo en [24, 696]: {np.max(error[m]):.3g} m")

plt.figure(figsize=(10, 5))
plt.semilogy(t, error)
plt.title("Error absoluto del spline cúbico natural (marea en 30 días)")
plt.xlabel("Tiempo t (horas)")
plt.ylabel("Error absoluto |h(t) - S(t)| (m, escala log)")
plt.grid(True, which="both", linestyle="--", alpha=0.6)
plt.tight_layout()
plt.show()
    