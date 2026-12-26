import sys
sys.dont_write_bytecode = True
from simpl import load
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): rs = load(sys.argv[1])
n = int(sys.argv[2]) if len(sys.argv) > 2 else len(rs)
rs.sort(key=lambda r: -r["fitness"])
sys.stdout.write("".join(" ".join([r["A"][i][j] for i in range(1, r["s"]) for j in range(i)] + r["b"]) + "\n" for r in rs[:n]))
