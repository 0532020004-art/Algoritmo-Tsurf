import numpy as np

SIGMA = 5.670374419e-8  # Stefan-Boltzmann [W/m2 K4]

# =====================================================
# FUNCIONES
# =====================================================
def dimensiones_medias(An_int, L_int, H_int, espesores):
    An_m, L_m, H_m = [], [], []

    for i in range(len(espesores) - 1):
        e_sum = sum(espesores[:i])

        An_m.append(An_int + espesores[i] + 2 * e_sum)
        L_m.append(L_int + espesores[i] + 2 * e_sum)
        H_m.append(H_int + espesores[i] + 2 * e_sum)

    return np.array(An_m), np.array(L_m), np.array(H_m)

def areas_medias(An_m, L_m, H_m):
    return 2 * (An_m * L_m + An_m * H_m + L_m * H_m)

def dimensiones_exteriores(An_int, L_int, H_int, espesores):
    e_total = sum(espesores)
    An_ext = An_int + 2 * e_total
    L_ext = L_int + 2 * e_total
    H_ext = H_int + 2 * e_total

    return An_ext, L_ext, H_ext

def area_exterior(An_ext, L_ext, H_ext):
    return 2 * (An_ext * L_ext + An_ext * H_ext + L_ext * H_ext)

def resistencia_conduccion(espesores, k, A_med):
    R_parcial = []
    for i in range(len(A_med)):
        R_i = espesores[i] / (k[i] * A_med[i])
        R_parcial.append(R_i)
    return np.array(R_parcial), np.sum(R_parcial)

def coeficientes_ABC(epsilon, h, A_ext, R_total, T_amb, T_int):
    A = epsilon * SIGMA * A_ext * R_total
    B = 1 + h * A_ext * R_total
    C = T_int + R_total * (h * A_ext * T_amb + epsilon * SIGMA * A_ext * T_amb**4)
    return A, B, C

def newton_raphson(A, B, C, k0=1.0, tol=1e-6, max_iter=100):
    k = k0
    for _ in range(max_iter):
        f = 2*k**3 + (2*C/A)*k - (B**2)/(4*A**2)
        df = 6*k**2 + (2*C/A)
        k_new = k - f/df
        if abs(k_new - k) < tol:
            return k_new
        k = k_new
    raise RuntimeError("Newton-Raphson no converge")

def temperatura_superficie(k, A, B):
    a = np.sqrt(2*k)
    b = -np.sqrt(k**2 + C/A)
    print(f"\na: {a:.1f} K/W")
    print(f"\nb: {b:.1f} K/W")
    return (-a + np.sqrt(a**2 - 4*(k + b))) / 2

# =====================================================
# PROGRAMA PRINCIPAL 
# =====================================================
# =====================================================
# A. INGRESO DE DATOS
# =====================================================
print("\n=== CÁLCULO TÉRMICO DETALLADO DEL HORNO ===\n")

# Geometría interior
An_int = float(input("Ancho interior [m]: "))
L_int = float(input("Largo interior [m]: "))
H_int = float(input("Altura interior [m]: "))

# Capas
n = int(input("\nNúmero de capas aislantes: "))
espesores = []
k = []

for i in range(n):
    print(f"\nCapa {i+1}")
    espesores.append(float(input("  Espesor [m]: ")))
    k.append(float(input("  Conductividad térmica k [W/mK]: ")))

# Condiciones térmicas
h = float(input("\nCoeficiente de convección exterior h [W/m²K]: "))
epsilon = float(input("Emisividad ε [-]: "))
T_amb = float(input("Temperatura ambiente [K]: "))
T_int = float(input("Temperatura interior [K]: "))

# =====================================================
# B. CÁLCULOS GEOMÉTRICOS
# =====================================================
An_m, L_m, H_m = dimensiones_medias(An_int, L_int, H_int, espesores)
A_med = areas_medias(An_m, L_m, H_m)

An_ext, L_ext, H_ext = dimensiones_exteriores(An_int, L_int, H_int, espesores)
A_ext = area_exterior(An_ext, L_ext, H_ext)

print("\n--- DIMENSIONES Y ÁREAS MEDIAS POR CAPA ---")
for i in range(len(A_med)):
    print(f"\nCapa {i+1}")
    print(f"  Ancho medio   : {An_m[i]:.4f} m")
    print(f"  Largo medio   : {L_m[i]:.4f} m")
    print(f"  Altura media  : {H_m[i]:.4f} m")
    print(f"  Área media    : {A_med[i]:.4f} m²")

A_med = np.append(A_med, A_ext)

print("\n--- DIMENSIONES EXTERIORES ---")
print(f"  Ancho exterior   : {An_ext:.4f} m")
print(f"  Largo exterior  : {L_ext:.4f} m")
print(f"  Altura exterior  : {H_ext:.4f} m")
print(f"  Área exterior   : {A_ext:.4f} m²")

# =====================================================
# C. CÁLCULOS DE RESISTENCIA POR CONDUCCIÓN
# =====================================================
R_parcial, R_total = resistencia_conduccion(espesores, k, A_med)

print("\n--- RESISTENCIAS TÉRMICAS POR CAPA ---")
for i, R in enumerate(R_parcial):
    print(f"Capa {i+1}: R = {R:.6f} K/W")

print(f"\nResistencia total por conducción: {R_total:.6f} K/W")

# =====================================================
# D. CÁLCULOS FINALES
# =====================================================
A, B, C = coeficientes_ABC(epsilon, h, A_ext, R_total, T_amb, T_int)
print(f"\nA: {A:.11f} K/W")
print(f"\nB: {B:.3f} K/W")
print(f"\nC: {C:.3f} K/W")

k_sol = newton_raphson(A, B, C)
print(f"\nk: {k_sol:.3f} K/W")

T_surf = temperatura_superficie(k_sol, A, B)
print(f"\nTemperatura superficial     : {T_surf:.2f} K")
print(f"Temperatura superficial     : {T_surf - 273.15:.2f} °C")