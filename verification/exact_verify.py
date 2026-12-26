"""Direct, integer-only verifier for the given 110/110/101/011 shape."""

def check(values):
    if len(values) != 8 or any(type(v) is not int or v <= 0 for v in values):
        raise ValueError("expected eight positive integers")
    a, b, c, d, e, f, g, h = values
    sums = (a+b, c+d, e+f, g+h)
    products = (a*c*e, b*d*g, f*h)
    return sums, products, len(set(values)) == 8


def valid(values):
    sums, products, distinct = check(values)
    return distinct and len(set(sums)) == len(set(products)) == 1


if __name__ == "__main__":
    import sys
    values = tuple(map(int, sys.argv[1:]))
    print("row sums, column products, distinct:", check(values))
    print("valid:", valid(values))
    sys.exit(0 if valid(values) else 1)
