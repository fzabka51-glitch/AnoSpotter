# Starter: liest code.txt, repariert Zeichen, startet die App und zeigt Fehler klar an
import html, pathlib, textwrap, traceback
import streamlit as st
if st.text_input("Bitte Passwort eingeben:", type="password") != "Spottergüri":
    st.stop()

name = bytes([99, 111, 100, 101, 46, 116, 120, 116]).decode()
f = pathlib.Path(__file__).parent / name
src = f.read_bytes().decode()
for i in range(5):
    src = html.unescape(src)
for a, b in ((160, 32), (65279, 32), (8220, 34), (8221, 34), (8222, 34), (8216, 39), (8217, 39)):
    src = src.replace(chr(a), chr(b))
zeilen = [z for z in src.splitlines() if not z.strip().startswith(chr(96) * 3)]
src = textwrap.dedent(chr(10).join(zeilen)).strip()
try:
    exec(compile(src, str(f), bytes([101, 120, 101, 99]).decode()))
except Exception as fehler:
    st.error(type(fehler).__name__ + chr(58) + chr(32) + str(fehler))
    st.code(traceback.format_exc()[-3000:])
