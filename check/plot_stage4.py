import matplotlib.pyplot as plt
import pandas as pd


df = pd.read_csv('stage4_result.csv', delimiter=' ', index_col=0, usecols=[0, 1,2], names=['step', 'norm', 'max'])

fig, (ax1, ax2) = plt.subplots(nrows=1, ncols=2)

ax1.plot(df.index, df['norm'], marker='o')
ax1.set_xticks(df.index)
ax1.set_yscale('log')
ax1.set_ylabel('Norm, Hz')
ax1.set_xlabel('Step')

ax2.plot(df.index, abs(df['max']), marker='o')
ax2.set_ylabel('Abs max, Hz')
ax2.set_xlabel('Step')
ax2.set_xticks(df.index)

plt.tight_layout()

plt.savefig('stage4_result.png')

print(df)
