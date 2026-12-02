# cmake -DIN=<file> -DOUT=<file.cpp> -DSYMBOL=<name> -P embed_file.cmake
# Writes a C++ source defining `extern const char SYMBOL[]` (the file's bytes, NUL-terminated) and
# `extern const unsigned long SYMBOL_size`.
file(READ "${IN}" hex HEX)
string(LENGTH "${hex}" hexlen)
math(EXPR size "${hexlen} / 2")
string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," bytes "${hex}")
string(REGEX REPLACE "(0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,0x..,)" "\\1\n" bytes "${bytes}")
file(WRITE "${OUT}.tmp" "// Generated from ${IN} by cmake/embed_file.cmake. Do not edit.\nnamespace fsf {\nextern const char ${SYMBOL}[] = {\n${bytes}0x00};\nextern const unsigned long ${SYMBOL}_size = ${size};\n}  // namespace fsf\n")
file(RENAME "${OUT}.tmp" "${OUT}")
