import sys, numpy as np
np.set_printoptions(linewidth=230, precision=6, suppress=True)
fn, k, s = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
L = open(fn).read().split("\n")[k].split(); r = float(L[0]); x = np.array([float(v) for v in L[1:]])
A = np.zeros((s, s)); n = 0
for i in range(1, s):
    for j in range(i): A[i, j] = x[n]; n += 1
b = x[n:]; c = A.sum(1)
print("|r| %.2e" % r); print(A); print("b", b); print("c", c)
f = lambda v: " ".join("%9.1e" % z for z in v)
print("C2 ", f(A@c-c**2/2)); print("C3 ", f(A@c**2-c**3/3)); print("D1 ", f(b@A-b*(1-c))); print("D2 ", f((b*c)@A-b*(1-c**2)/2))
