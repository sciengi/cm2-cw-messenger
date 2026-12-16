import numpy as np

data = np.loadtxt(
    "check/stage3_obs_minus_model.csv",
    delimiter=",",
    skiprows=1
)

errors = data[:, -1]
idx = np.argmax(np.abs(errors))

print("RMS:", np.sqrt(np.mean(errors**2)))
print("Median absolute error:", np.median(np.abs(errors)))
print("Maximum absolute error:", np.abs(errors[idx]))
print("Worst observation:", data[idx])

errors = np.delete(errors, idx)
print("RMS without worst observation:", np.sqrt(np.mean(errors**2)))