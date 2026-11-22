
import numpy as np
import matplotlib.pyplot as plt

datfile = open('splines.dat', 'r')  # FIXME:
# datfile.readline()  # Skip initial points
labels = datfile.readline().split()[1:]  # sin sin_interp exp exp_interp

df = np.fromfile(datfile, sep=' ').reshape(1000, -1)

x = df[:, 0]

target = {}
for i, name in enumerate(labels):
    target[name] = df[:, i + 1]

for i in range(0, len(labels), 2):
    orig, interp = target[labels[i]], target[labels[i + 1]]
    plt.figure() 
    plt.plot(x, orig,   'b--', label=labels[i])
    plt.plot(x, interp, 'C1-', label=labels[i + 1])
    plt.legend()
    plt.savefig(f'test_cubic_spline_{labels[i]}.png')
