# FDM_Poisson1D.py
import numpy as np
import matplotlib.pyplot as plt
import time

# ------------------------
# Parametri
# ------------------------
N = 101               # numero di punti totali
x = np.linspace(0,1,N)
h = x[1]-x[0] # passo di griglia - ovvero tra due nodi consecutivi
# print(f"Punti di griglia: {N}, passo h = {h}.\n Lista punti x:\n {x}")

# ------------------------
# Sorgente f(x)
# ------------------------
f = (np.pi**2) * np.sin(np.pi * x)

# ------------------------
# Costruzione del sistema lineare A u = b
# ------------------------
n_int = N-2  # numero di nodi interni
# Matrice A diagonale
# matrice dei coefficienti che reppresenta la derivata seconda con le differenze finite
A = np.diag(2*np.ones(n_int)) + np.diag(-1*np.ones(n_int-1),1) + np.diag(-1*np.ones(n_int-1),-1)
A = A / h**2
# Vettore b -> parto dall'indice 1 fino a N-2 (nodi interni)
b = f[1:-1] 

# ------------------------
# Risoluzione del sistema
# ------------------------
t0 = time.time()
# Risolvo il sistema lineare per i nodi interni -> non calcola davvero l'inversa
u_int = np.linalg.solve(A, b)
t_fdm = time.time() - t0

# Inseriamo le condizioni al contorno
u_fdm = np.zeros(N)
u_fdm[1:-1] = u_int

# ------------------------
# Soluzione esatta
# ------------------------
u_exact = np.sin(np.pi * x)

# ------------------------
# Calcolo errore relativo L2
# ------------------------
relL2 = np.linalg.norm(u_fdm - u_exact) / np.linalg.norm(u_exact)

# ------------------------
# Output
# ------------------------
print(f"Numero punti: {N}")
print(f"Tempo calcolo FDM: {t_fdm:.6f} s")
print(f"Errore relativo L2: {relL2:.3e}")

# ------------------------
# Plot
# ------------------------
plt.figure(figsize=(8,4))
plt.plot(x, u_exact, label='Soluzione esatta', linewidth=2)
plt.plot(x, u_fdm, '--', label='FDM', alpha=0.9)
plt.xlabel("x")
plt.ylabel("u(x)")
plt.title("Poisson 1D: Soluzione esatta vs FDM")
plt.legend()
plt.grid(True)
plt.show()

# ------------------------
# Residuo su griglia
# ------------------------
residuo = - (np.roll(u_fdm,-1) - 2*u_fdm + np.roll(u_fdm,1)) / h**2 - f
residuo[0] = residuo[-1] = 0  # BC
plt.figure(figsize=(8,3))
plt.plot(x, residuo, label='Residuo FDM')
plt.hlines(0,0,1,colors='k',linestyle='--',alpha=0.3)
plt.xlabel("x")
plt.ylabel("Residuo")
plt.title("Residuo PDE su griglia")
plt.legend()
plt.grid(True)
plt.show()
