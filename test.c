#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "wlt.h"

static unsigned char *load_file(const char *path, size_t *out_len)
{
    FILE *f = fopen(path, "rb");
    long sz;
    unsigned char *buf;
    if (!f) {
        fprintf(stderr, "无法打开输入文件: %s\n", path);
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        fclose(f);
        return NULL;
    }
    sz = ftell(f);
    if (sz < 0) {
        fclose(f);
        return NULL;
    }
    rewind(f);
    buf = (unsigned char *)malloc((size_t)(sz ? sz : 1));
    if (!buf) {
        fclose(f);
        return NULL;
    }
    if (sz > 0 && fread(buf, 1, (size_t)sz, f) != (size_t)sz) {
        free(buf);
        fclose(f);
        return NULL;
    }
    fclose(f);
    *out_len = (size_t)sz;
    return buf;
}

int main(int argc, char **argv)
{
    const char *in_path = "test.wlt";
    const char *out_path = "test.bmp";
    int transparent = 0;
    int pos_args = 0;
    int i;
    size_t len = 0;
    unsigned char *data;
    WltImage img;

    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-t") == 0 || strcmp(argv[i], "--transparent") == 0) {
            transparent = 1;
        } else if (pos_args == 0) {
            in_path = argv[i];
            pos_args++;
        } else if (pos_args == 1) {
            out_path = argv[i];
            pos_args++;
        }
    }

    data = load_file(in_path, &len);
    if (!data)
        return 1;

    printf("输入: %s (%zu 字节)\n", in_path, len);
    if (wlt_decode(data, len, transparent, &img) != 0) {
        fprintf(stderr, "解码失败\n");
        free(data);
        return 1;
    }
    free(data);

    printf("解码成功: %dx%d, %d 通道%s\n",
           img.width, img.height, img.channels,
           transparent && img.channels == 4 ? "（透明）" : "");

    if (wlt_save_bmp(out_path, &img) != 0) {
        fprintf(stderr, "写入 BMP 失败: %s\n", out_path);
        wlt_image_free(&img);
        return 1;
    }
    printf("已输出: %s\n", out_path);
    wlt_image_free(&img);
    return 0;
}
