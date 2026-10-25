# coding: utf-8
import numpy as np
import matplotlib.pyplot as plt

datfile = open('spline.dat', 'r')
datfile.readline()
datfile.readline()

df = np.fromfile(datfile, sep=' ').reshape(1000, 3)

x = df[:, 0]
g = df[:, 1]
f = df[:, 2]

plt.plot(x, g, label='Interp')
plt.plot(x, f, label='Original')

plt.legend()

plt.savefig('spline.png')
