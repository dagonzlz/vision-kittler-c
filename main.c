#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    size_t width, height;
    unsigned char *pixels;
} GrayImage;

typedef struct {
    int threshold;
    double cost, dark_mean, light_mean;
} Threshold;

static int read_token(FILE *in, char *word, size_t capacity)
{
    int ch;
    do {
        ch = fgetc(in);
        if (ch == '#') {
            do { ch = fgetc(in); } while (ch != EOF && ch != '\n');
        }
    } while (ch != EOF && isspace(ch));

    size_t length = 0;
    while (ch != EOF && ch != '#' && !isspace(ch)) {
        if (length + 1 >= capacity) return 0;
        word[length++] = (char)ch;
        ch = fgetc(in);
    }
    if (ch == '#') ungetc(ch, in);
    word[length] = '\0';
    return length > 0;
}

static int read_number(FILE *in, size_t *number)
{
    char word[32], *end;
    if (!read_token(in, word, sizeof(word)) || !isdigit((unsigned char)word[0])) return 0;
    errno = 0;
    unsigned long value = strtoul(word, &end, 10);
    if (errno || *end || value > SIZE_MAX) return 0;
    *number = (size_t)value;
    return 1;
}

static int read_pgm(FILE *in, GrayImage *image)
{
    char magic[8];
    size_t max_value;
    if (!read_token(in, magic, sizeof(magic)) || strcmp(magic, "P2") != 0
        || !read_number(in, &image->width) || !read_number(in, &image->height)
        || !read_number(in, &max_value) || max_value != 255
        || !image->width || !image->height || image->width > SIZE_MAX / image->height) {
        return 0;
    }

    size_t count = image->width * image->height;
    image->pixels = malloc(count);
    if (!image->pixels) return 0;
    for (size_t i = 0; i < count; ++i) {
        size_t value;
        if (!read_number(in, &value) || value > 255) return 0;
        image->pixels[i] = (unsigned char)value;
    }
    return 1;
}

static int find_threshold(const GrayImage *image, Threshold *best)
{
    size_t histogram[256] = {0};
    size_t total = image->width * image->height;
    double weighted = 0.0, squared = 0.0;
    for (size_t i = 0; i < total; ++i) {
        int intensity = image->pixels[i];
        ++histogram[intensity];
        weighted += intensity;
        squared += intensity * intensity;
    }

    double dark_sum = 0.0, dark_squared = 0.0;
    size_t dark_count = 0;
    best->cost = INFINITY;
    for (int t = 0; t < 255; ++t) {
        size_t bucket = histogram[t];
        dark_count += bucket;
        dark_sum += (double)t * bucket;
        dark_squared += (double)t * t * bucket;
        if (dark_count == 0 || dark_count == total) continue;

        size_t light_count = total - dark_count;
        double m0 = dark_sum / dark_count;
        double m1 = (weighted - dark_sum) / light_count;
        double v0 = dark_squared / dark_count - m0 * m0;
        double v1 = (squared - dark_squared) / light_count - m1 * m1;
        if (v0 <= 0.0 || v1 <= 0.0) continue;

        /* Minimum classification error under a two-Gaussian model. */
        double p0 = (double)dark_count / total, p1 = (double)light_count / total;
        double cost = 1.0 + p0 * log(v0) + p1 * log(v1)
                      - 2.0 * (p0 * log(p0) + p1 * log(p1));
        if (cost < best->cost) *best = (Threshold){t, cost, m0, m1};
    }
    return isfinite(best->cost);
}

static int write_mask(FILE *out, const GrayImage *image, int cutoff)
{
    if (fprintf(out, "P2\n%zu %zu\n255\n", image->width, image->height) < 0) return 0;
    for (size_t y = 0; y < image->height; ++y) {
        for (size_t x = 0; x < image->width; ++x) {
            int value = image->pixels[y * image->width + x] > cutoff ? 255 : 0;
            if (fprintf(out, "%d%c", value, x + 1 == image->width ? '\n' : ' ') < 0)
                return 0;
        }
    }
    return 1;
}

int main(int argc, char **argv)
{
    GrayImage image = {0};
    Threshold result;
    if (argc != 3) {
        fprintf(stderr, "Uso: %s entrada.pgm mascara.pgm\n", argv[0]);
        return 1;
    }
    FILE *in = fopen(argv[1], "r");
    if (!in) {
        perror(argv[1]);
        return 1;
    }
    int valid = read_pgm(in, &image);
    fclose(in);
    if (!valid || !find_threshold(&image, &result)) {
        fputs(valid ? "No se encontró un umbral con dos varianzas positivas.\n"
                    : "Entrada inválida: se requiere una imagen PGM P2 de 8 bits.\n", stderr);
        free(image.pixels);
        return 1;
    }
    FILE *out = fopen(argv[2], "w");
    if (!out) {
        perror(argv[2]);
        free(image.pixels);
        return 1;
    }
    int saved = write_mask(out, &image, result.threshold);
    if (fclose(out) != 0) saved = 0;
    free(image.pixels);
    if (!saved) {
        fputs("No se pudo guardar la máscara.\n", stderr);
        return 1;
    }
    printf("Umbral: %d\nIntensidad media por clase: %.2f y %.2f\n",
           result.threshold, result.dark_mean, result.light_mean);
    return 0;
}
