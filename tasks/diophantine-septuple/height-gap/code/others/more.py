from scan import *

for j in range(1, 6):
    for s in others:
        for I in ["".join(v) for v in combinations("123456", 5)] + ["123456"]:
            if j < len(I):
                check(s, I, 300000, "branch" + str(j))
