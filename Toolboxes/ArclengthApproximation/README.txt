The code in this toolbox was written by P.Petracek in course of 
research and development at

Czech Technical University in Prague, 
Department of Mechanical Engineering,
Research Center of Manufacturing Technology (RCMT),
Horska 3
Prague
128 00
Czech Republic

The code implements two approaches to spline arc-length parametrization:

1. 'StandardPolynomial' - approach described in:
[Heng, M., Erkormaz, K.] Design of a NURBS interpolator with minimal
feed fluctuation and continuous feed rate capability. INTERNATIONAL
JOURNAL OF MACHINE TOOLS & MANUFACTURE 2010 Vol. 50 Issue 3, 
Pages 281--293, DOI: 10.1016/j.ijmachtools.2009.11.005

The approach uses piecewise fitting with 5th degree polynomials to capture 
the relationship between the natural parametrization and arclength.

2. 'Chebyshev' - original approach that uses piecewise approximation 
of the derivative with respect to arclength by Chebyshev polynomials. 
The solution is inspired by the following post:
https://fullnitrous.com/post/RUnyh

The Chebyshev approach mitigates the problem of oscillatory behavior 
of the 5th degree spline approximation proposed by Heng and Erkorkmaz. 