
from fractions import Fraction as F

MERCURY_ORBITAL_ECCENTRICITY = F('0.2056')

# See [Mercury’s rotational parameters from MESSENGER image and laser altimeter data: A feasibility study](http://dx.doi.org/10.1016/j.pss.2015.05.006.)
g88_1 = F('1.866532672272e-4')
g88_fraqtions = [ g88_1 ]

# See Table B.2 in [A&A 674, A227 (2023)](https://doi.org/10.1051/0004-6361/202245790) 
G20q = {
    -7: lambda e: F(15625, 129024) * e**7,
    -6: lambda e: F(4, 45) * e**6,
    -5: lambda e: F(81, 1280) * e**5 + F(81, 2048) * e**7,
    -4: lambda e: F(1, 24) * e**4 + F(7, 240) * e**6,
    -3: lambda e: F(1, 48) * e**3 + F(11, 768) * e**5 + F(313, 30720) * e**7,
    -2: lambda e: F(0),
    -1: lambda e: -F(1, 2) * e + F(1, 16) * e**3 - F(5, 384) * e**5 - F(143, 18432) * e**7,
     0: lambda e: 1 - F(5, 2) * e**2 + F(13, 16) * e**4 - F(35, 288) * e**6,
     1: lambda e: F(7, 2) * e - F(123, 16) * e**3 + F(489, 128) * e**5 - F(1763, 2048) * e**7,
     2: lambda e: F(17, 2) * e**2 - F(115, 16) * e**4 + F(601, 48) * e**6,
     3: lambda e: F(845, 48) * e**3 - F(32525, 768) * e**5 + F(208225, 6144) * e**7,
     4: lambda e: F(533, 16) * e**4 - F(13827, 160) * e**6,
     5: lambda e: F(228347, 384) * e**5 - F(3071075, 18432) * e**7,
     6: lambda e: F(73369, 720) * e**6,
     7: lambda e: F(12144273, 71680) * e**7,
}

def G201(k, e):
    return ( G20q[k - 1](e) - G20q[k + 1](e) ) / F(k ** 2)

for k in range(2, 5 + 1):
    k_index = k - 2
    g88_fraq = g88_fraqtions[k_index] * ( G201(k + 1, MERCURY_ORBITAL_ECCENTRICITY) / G201(k, MERCURY_ORBITAL_ECCENTRICITY) )
    g88_fraqtions.append(g88_fraq)

for g in g88_fraqtions:
    print(f'{float(g):.16f}')
    