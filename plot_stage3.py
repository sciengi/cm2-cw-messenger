import matplotlib.pyplot as plt
import numpy as np

data = np.genfromtxt("check/stage3_obs_minus_model.csv", delimiter=",", names=True)
data = data[np.abs(data["obs_F2_Hz"]) < 1e9]
data = np.atleast_1d(data)
data = np.sort(data, order="t3_et_s")

time = (data["t3_et_s"] - data["t3_et_s"][0]) / 3600
error = data["obs_minus_model_Hz"]

plt.plot(time, error, ".", markersize=3)
plt.xlabel("Время от первого наблюдения, ч")
plt.ylabel("OBS - model, Гц")
plt.grid()
plt.tight_layout()
plt.savefig("check/stage3_residuals.png")
plt.show()
