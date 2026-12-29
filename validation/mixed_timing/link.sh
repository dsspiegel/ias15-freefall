set -eu
for k in stock single kep; do
 L=$PWD/build/$k/src
 cc -O3 -std=c11 -D_GNU_SOURCE -I"$L" bench.c -o build/$k/run "$L/librebound.so" -Wl,-rpath,"$L" -lm
done
