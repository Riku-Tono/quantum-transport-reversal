"""Two different notions of strict total positivity. Exact sign witnesses."""
from pathlib import Path
import csv
from couplings import fmpq, exact

def main():
    path = Path(__file__).resolve().with_name("total_positivity.csv")
    with path.open("w",encoding="utf-8",newline="") as file:
        writer = csv.writer(file,lineterminator="\n")
        writer.writerow(["matrix","N","exact_c_N","decimal_c_N"])
        for kind, size, f in (
            ("Toeplitz",7,lambda j:fmpq(1,2**(j*j-1))),
            ("Hankel",6,lambda j:fmpq(1,j**4)),
        ):
            for N in range(3,size+1):
                v = exact([f(j) for j in range(1,N)])
                if not (v<0 if N==size else v>0):
                    raise ArithmeticError((kind,N,v))
                writer.writerow([kind,N,v,float(v)])
            print(kind,size,float(v))
    print("PASS")

if __name__ == "__main__":
    main()
