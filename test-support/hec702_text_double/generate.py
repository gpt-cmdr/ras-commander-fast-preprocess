"""Deterministic invariant decimal inputs for the Windows x86 parse oracle."""

from decimal import Decimal, localcontext
import argparse
import struct
import random

SEED = 0x70248

def cases(count: int):
    rng = random.Random(SEED)
    controls = ("0", "-0", "-0.0", "-0e-30", "+000.000", "-1e-400",
                "1e-324", "-3e-324", "1.7976931348623157e308",
                "1.7976931348623159e308", "1e+999999", "1e-999999",
                "1.", ".1", "+.1E+017", " 1.25 ", "1e", ".", "++1")
    yield from controls[:count]
    for i in range(len(controls), count):
        if i % 100 == 0:
            bits = rng.randrange(0x7fefffffffffffff)
            left = struct.unpack(">d", bits.to_bytes(8, "big"))[0]
            right = struct.unpack(">d", (bits + 1).to_bytes(8, "big"))[0]
            with localcontext() as ctx:
                ctx.prec = 1200
                mid = (Decimal.from_float(left) + Decimal.from_float(right)) / 2
                neighbor = (Decimal.from_float(right) - Decimal.from_float(left)) / 10**8
                near = mid + rng.choice((-neighbor, 0, neighbor))
                yield str(near.copy_negate() if rng.getrandbits(1) else near)
            continue
        width = 15 + i % 3
        digits = str(rng.randrange(10 ** (width - 1), 10**width))
        split = rng.randrange(width + 1)
        fraction = digits[:split] + "." + digits[split:]
        if i % 11 == 0:
            fraction = "000" + fraction + "0000"
        exponent = rng.randrange(-345, 315) if i % 2 else rng.randrange(-25, 26)
        sign = ("-", "+", "")[rng.randrange(3)]
        yield sign + fraction + ("e" if i % 2 else "E") + f"{exponent:+05d}"

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=argparse.FileType("wb"))
    parser.add_argument("--count", type=int, default=1_000_000)
    args = parser.parse_args()
    with args.output as stream:
        for value in cases(args.count):
            stream.write(value.encode("ascii") + b"\n")
