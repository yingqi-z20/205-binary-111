"""Ternary signed digits or binary digits on one residue class, or well separated."""


def check(gap, signed, regular, width):
    # Only consecutive nonzero positions whose difference is in
    # gap, gap+step, gap+2*step, ... are permitted.
    step = gap if regular else 1
    count = far = 0
    g = 3
    high_mod = 1 << (2*width)
    for v in range(1, width+1):
        g = g*g % high_mod                    # 3^(2^v)
        mod = 1 << (v+width)
        powers = [(g % mod, pow(g, -1, mod)) if signed else (g % mod,)]
        stack = [(0, 205*y % mod) for y in powers[0]]
        end = 0
        while stack:
            h, x = stack.pop()
            y = x >> v
            mask = y & (y >> 1) & (y >> 2)
            if not mask:
                raise ValueError((gap, v, h, "precision exhausted"))
            p = (mask & -mask).bit_length()-1
            count += 1
            end = max(end, p)
            for b in range(h+gap, p+1, step):
                while len(powers) <= b//step:
                    row = powers[-1]
                    for _ in range(step):
                        row = tuple((a*a) % mod for a in row)
                    powers.append(row)
                for z in powers[b//step]:
                    stack.append((b, (x*z) % mod))
        far = max(far, end)
        if v >= 8 and end <= v:
            return count, v, far
    raise ValueError("no stable valuation")


if __name__ == "__main__":
    for signed, lo, gap in [(False, 9, 29), (True, 14, 38)]:
        print("signed" if signed else "unsigned")
        print("gap", gap, check(gap, signed, False, 1024))
        rows = []
        for d in range(lo, gap):
            item = check(d, signed, True, 2048 if d == 9 else 512)
            print("step", d, item)
            rows.append(item)
        print("total / largest", sum(x[0] for x in rows),
              max(x[1] for x in rows), max(x[2] for x in rows))
