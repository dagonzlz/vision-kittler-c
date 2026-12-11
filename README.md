# Segmentación de imágenes con el método de Kittler en C

Demostración de portafolio basada en un trabajo de **Visión por Computador (IE-0449)** de la Universidad de Costa Rica. Esta versión independiente utiliza imágenes PGM ASCII de 8 bits y un ejemplo sintético.

El programa construye el histograma de intensidades y busca un umbral automático con el criterio de mínimo error de Kittler e Illingworth. Evalúa las probabilidades y varianzas de las dos clases con sumas acumuladas del histograma, luego guarda una máscara binaria. Los niveles menores o iguales al umbral se guardan como 0 y los mayores como 255.

## Compilar y ejecutar

```sh
gcc -std=c17 -O2 -Wall -Wextra -Wpedantic main.c -lm -o kittler
./kittler ejemplo.pgm mascara.pgm
```

El ejemplo contiene cuatro columnas oscuras y cuatro claras. El programa informa un umbral de 26 y genera una máscara con 16 píxeles de cada clase. Varios umbrales dentro del hueco entre clases producen la misma máscara. La implementación conserva el primero que minimiza el criterio.

La entrada debe ser un PGM `P2` con valor máximo 255. El algoritmo requiere dos clases de varianza positiva y devuelve un error si la imagen carece de un umbral válido bajo ese modelo.
