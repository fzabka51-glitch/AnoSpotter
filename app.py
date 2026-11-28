# Starter: liest code.txt, repariert beim Kopieren veraenderte Zeichen und startet die App
import html, pathlib, textwrap
name = bytes([99, 111, 100, 101, 46, 116, 120, 116]).decode()
f = pathlib.Path(__file__).parent / name
src = html.unescape(f.read_bytes().decode())
src = src.replace(chr(160), chr(32)).replace(chr(65279), chr(32))
src = textwrap.dedent(src).strip()
exec(compile(src, str(f), bytes([101, 120, 101, 99]).decode()))
