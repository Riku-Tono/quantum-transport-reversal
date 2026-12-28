"""Finite-lattice test at and on both sides of 1/4. No asymptotics used in lattice()."""
from csv import writer
from direct import BASE, check, lattice, A, Q
from pole import D


def main():
    with (BASE/"results"/"pole_lattice.csv").open("w",encoding="utf-8",newline="") as fp:
        w = writer(fp, lineterminator="\n")
        w.writerow(["beta","n","C_n","M2","C_n_plus_D_M2","C_n_plus_D_log_n_if_quarter"])
        for b in [Q(6,25),Q(1,4),Q(13,50)]:
            for n in [32,128,512,2048]:
                c,_ = lattice(n, b, 55)
                m2 = sum((A(Q(n,j))**A(4*b) for j in range(1,n+1)),A(0))/n
                if b == Q(1,4):
                    check(m2.contains(sum((Q(1,j) for j in range(1,n+1)),Q(0))), n)
                r = c + D(b)*m2
                check(r.rad() < A("1e-33"),(b,n,r))
                v = (c+D(b)*A(n).log()).str(22) if b == Q(1,4) else ""
                w.writerow([str(b),n,c.str(22),m2.str(22),r.str(22),v])
                print(b,n,c.str(9),r.str(9),v,flush=True)
    print("PASS lattice enclosures around the pole")


if __name__ == "__main__":
    main()
