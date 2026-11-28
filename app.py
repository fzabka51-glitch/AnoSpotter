# Starter: liest code.txt, repariert beim Kopieren veraenderte Zeichen und startet die App
import html, pathlib, textwrap


name = bytes([99, 111, 100, 101, 46, 116, 120, 116]).decode()
f = pathlib.Path(__file__).parent / name
src = f.read_bytes().decode()
for i in range(5):
    src = html.unescape(src)
for a, b in ((160, 32), (65279, 32), (8220, 34), (8221, 34), (8222, 34), (8216, 39), (8217, 39)):
    src = src.replace(chr(a), chr(b))
zeilen = [z for z in src.splitlines() if not z.strip().startswith(chr(96) * 3)]
src = textwrap.dedent(chr(10).join(zeilen)).strip()
exec(compile(src, str(f), bytes([101, 120, 101, 99]).decode()))
