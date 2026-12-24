# cm2-cw-messenger

> Для запуска программы нужны ресурсы предоставленные преподавателем: распакуй их в корень репо (папку eph)

### Stage 1

![Stage1 error plot](./check/stage1_result.png)

### Stage 2

![Stage2 error plot](./check/stage2_result.png)

### Stage 3

> См. аналогичный график с Stage1, первый без зануления коэффициента, второй с, см. messenger/mercury_grav.cpp

![Stage3 orbit error plot](./check/stage3_orbit_with_grav.png)

![Stage3 orbit error plot](./check/stage3_grav_with_removed_first_harmonic.png)

> Невязки для F2

![Stage3 f2 residuals error plot](./check/stage3_residuals.png)

### Stage 4

> Итерации метода Гаусса-Ньютона

![Stage4 residuals norm plot](./check/stage4_result.png)

> Промежуточные невязки

![0](./check/stage4/0.png)
![1](./check/stage4/1.png)
![2](./check/stage4/2.png)
![3](./check/stage4/final.png)

> Результат если отфильтровать данные

![Stage4 result with filtered points](./check/stage4/final_filtered.png)




