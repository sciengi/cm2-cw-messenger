import matplotlib.pyplot as plt
import numpy as np

# FILEPATH = "./stage3_obs_minus_model.csv"
# "./stage3_residuals.png
# num = int(input())
# FILEPATH = f'stage4/{num}.csv'
# OUTNAME = f'stage4/{num}.png'

FILEPATH = "./stage3_obs_minus_model.csv"
OUTNAME = "final.png"

data = np.genfromtxt(
    FILEPATH, delimiter=",", names=True
)
data = np.sort(np.atleast_1d(data), order="t3_et_s")
errors = data["obs_minus_model_Hz"]

if len(data) == 0 or not np.all(np.isfinite(errors)):
    raise ValueError("Нет корректных результатов расчета")

# Аномальное наблюдение из строки 84 файла obs_4.txt.
invalid = (
    (data["recv_id"] == 34)
    & (data["transm_id"] == 34)
    & np.isclose(data["t3_et_s"], 354049946.685611, atol=0.001, rtol=0)
    & np.isclose(data["obs_F2_Hz"], 1686620018.390782356, atol=0.001, rtol=0)
)
valid = ~invalid

if not np.any(valid):
    raise ValueError("Нет наблюдений для построения графика")

rms_all = np.sqrt(np.mean(errors**2))
rms = np.sqrt(np.mean(errors[valid]**2))

print(f"Наблюдений: {len(data)}")
print(f"RMS по всем наблюдениям: {rms_all:.6f} Гц")
print(f"Исключено аномальных наблюдений: {invalid.sum()}")
print(f"RMS без аномального наблюдения: {rms:.6f} Гц")
print(f"Медиана абсолютной ошибки: {np.median(np.abs(errors[valid])):.6f} Гц")
print(f"Максимальная абсолютная ошибка: {np.max(np.abs(errors[valid])):.6f} Гц")

time = (data["t3_et_s"] - data["t3_et_s"][0]) / 3600

plt.plot(time[valid], errors[valid], ".", markersize=3)
plt.xlabel("Время от первого наблюдения, ч")
plt.xticks(list(range(25)))
plt.ylabel("OBS - model, Гц")
plt.title(f"RMS = {rms:.4f} Гц" + (" (без аномального наблюдения)" if invalid.any() else ""))
plt.grid()
plt.tight_layout()
plt.savefig(OUTNAME, dpi=150)
plt.show()
