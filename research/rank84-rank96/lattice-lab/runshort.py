from verify_7scalar import *
r=short_vectors(OUT/'short7.txt')
for i in (0,1,3,7,11):check(OUT/f'scalar{i}.log',i,r)
