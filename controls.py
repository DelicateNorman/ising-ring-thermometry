from ring import witness

a = ["1", "1", "1"]
b = [".37", ".37", ".37"]
bad = [
    None,
    [],
    False,
    {},
    [a],
    [a, a],
    [a, a, "1", "1"],
    ["111", a, "1"],
    [a, a[:2], "1"],
    [a[:2], a[:2], "1"],
    [b, b, "0.59"],
    [b, b, "0.54"],
    [b, b, "0.001"],
    [a, a, "0.1"],
]
for item in [False, None, -1, 1.0, "0", "-1", "?", "1/0", "inf"]:
    bad.extend([[a, a, item], [a, [item, "1", "1"], "1"], [["1", item, "1"], a, "1"]])
for row in bad:
    try:
        witness(row)
    except (ValueError, ArithmeticError):
        continue
    raise RuntimeError("invalid or false witness accepted")
print(len(bad), "bad inputs rejected")
