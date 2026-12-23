"""Small mutations of genuine certificates must fail verification."""

import csv

from cover import BASE, prime_set, verify


def reject(row, known):
    try:
        verify(row, known)
    except AssertionError:
        return
    raise AssertionError("Corrupt certificate accepted")


def main():
    known = prime_set()
    rows = {
        (r["triple"], r["anchor"]): r
        for r in csv.DictReader((BASE / "cover.csv").read_text().splitlines())
    }
    one = rows["136", "5"]
    many = rows["146", "2"]
    assert verify(one, known) == 1 and verify(many, known) == 30
    reject(dict(one, identities="29=0.0"), known)
    reject(dict(one, identities="17=0.1"), known)
    reject(dict(many, identities=many["identities"].replace("-1=2.1", "-1=2.0")), known)
    reject(dict(many, bad_primes="2 3"), known)
    reject(dict(many, identities=many["identities"] + " 229=8.0"), known)
    reject(dict(many, identities=many["identities"].replace("229=8.0", "")), known)
    print("Six altered parity certificates rejected.")


if __name__ == "__main__":
    main()
