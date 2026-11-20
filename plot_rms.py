import matplotlib.pyplot as plt
import numpy as np

F_10B_NAME = "results_N.txt"
F_10B_EIH_NAME = "results_EIH.txt"
INITIAL_ET = 354398178.186

res1 = np.loadtxt(F_10B_NAME)
res2 = np.loadtxt(F_10B_EIH_NAME)

time1 = [res1[i][0] for i in range(len(res1))]
t_hours1 = (res1[:, 0] - INITIAL_ET) / 3600
errors1 = res1[:, 13]

time2 = [res2[i][0] for i in range(len(res2))]
t_hours2 = (res2[:, 0] - INITIAL_ET) / 3600
errors2 = res2[:, 13]

idx1 = np.argmax(errors1)
idx2 = np.argmax(errors2)

print(f"Максимальная ошибка при 10 телах: {errors1[idx1]:.6f} км")
print(f"Время максимума: {t_hours1[idx1]:.3f} ч")
print(f"Максимальная ошибка при 10 телах + ЕИХ: {errors2[idx2]:.6f} км")
print(f"Время максимума: {t_hours2[idx2]:.3f} ч")

plt.plot(t_hours1, errors1, label = "10 тел", c = "b")
plt.plot(t_hours2, errors2, label = "10 тел + ЕИХ", c = "r")
plt.title("График зависимости ошибки от времени")
plt.legend()
plt.xlabel("Время, ч")
plt.ylabel("Ошибка, км")
plt.xticks(np.arange(0, 25, 2))
# plt.yticks(np.arange(0, int(max([max(errors1), max(errors2)]) + 1), 1))

plt.grid()
plt.savefig('result.png')

plt.show()

# Разность координат двух моделей
if not np.array_equal(res1[:, 0], res2[:, 0]):
    raise ValueError("Временные точки моделей не совпадают")

diff = res1[:, 1:4] - res2[:, 1:4]
dist = np.linalg.norm(diff, axis=1)

idx = np.argmax(dist)

print(f"Максимальное расхождение траекторий: {dist[idx] * 1000:.6f} м")
print(f"Время максимума: {t_hours1[idx]:.3f} ч")

plt.figure()
plt.plot(t_hours1, dist * 1000, c="g")
plt.title("Расхождение траекторий Ньютона и ЭИХ")
plt.xlabel("Время, ч")
plt.ylabel("Расхождение, м")
plt.xticks(np.arange(0, 25, 2))
plt.grid()

plt.savefig("difference.png")
plt.show()
