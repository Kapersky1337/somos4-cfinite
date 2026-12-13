\p 60
E = ellinit([0,0,1,-1,0]);
P = [0,0];
print("conductor ", ellglobalred(E)[1], "  order of P (0 means infinite): ", ellorder(E,P));
print("ellheight(P) = ", ellheight(E,P));
print("2*ellheight(P) = ", 2*ellheight(E,P));
om = E.omega; print("E.omega = ", om);
z = ellpointtoz(E,P); print("ellpointtoz(P) = ", z);
w1 = real(om[1])/2; print("omega1 = ", w1);
th = (real(z) % (2*w1))/w1; print("theta candidates: ", th, "  ", 2 - th);
for(k=1,6, print(k, "P = ", ellmul(E,P,k)));
print("torsion subgroup: ", elltors(E));
\\ Remark 4.7: s(n) = z_{2n-3} with x(kP) = x_k/z_k^2 on the minimal model, and x((2n-3)P) = 1 - s(n-1)s(n+1)/s(n)^2
N = 200; s = vector(N+1); for(i=1,4, s[i]=1); for(m=5,N+1, s[m]=(s[m-1]*s[m-3]+s[m-2]^2)/s[m-4]);
ok = 1; Q = P; P2 = ellmul(E,P,2);
for(n=2, N-1, if(n > 2, Q = elladd(E,Q,P2)); d = denominator(Q[1]); if(!issquare(d) || sqrtint(d) != s[n+1] || Q[1] != 1 - s[n]*s[n+2]/s[n+1]^2, ok = 0));
print("s(n) = z_(2n-3) and x((2n-3)P) = 1 - s(n-1)s(n+1)/s(n)^2 for 2 <= n <= ", N-1, ": ", ok);
\\ Luca-Ward short model Y^2 = X^3 - 16X + 16 with X = 4x: denominators z_k/2 if 5 | k, else z_k
E2 = ellinit([-16,16]); R1 = [0,4]; R = R1; Q = P; ok2 = ellisoncurve(E2,R1);
for(k=1, 400, if(k > 1, R = elladd(E2,R,R1); Q = elladd(E,Q,P)); z = sqrtint(denominator(Q[1])); z2 = sqrtint(denominator(R[1])); if(R[1] != 4*Q[1] || z2 != if(k%5, z, z/2), ok2 = 0));
print("short model: X(kP) = 4 x(kP) and z'_k = z_k/2 if 5 | k, else z_k, for 1 <= k <= 400: ", ok2);
print("#E(F_2) = ", ellcard(E,2), ", order of P mod 2 = ", ellorder(ellinit(E,2), [0,0]));
quit
