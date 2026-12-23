#ifndef WLT_H
#define WLT_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* 解码后的图像，pixels 逐行存储（顶行在前）。
   channels: 1 = 灰度, 3 = RGB, 4 = RGBA（透明模式，背景 alpha=0）。 */
typedef struct WltImage {
    int width;
    int height;
    int channels;
    unsigned char *pixels;
} WltImage;

/* 解码 WLT 数据（至少 1024 字节）。
   transparent 非 0 时不合成背景与平滑，输出 RGBA；灰度图始终输出单通道。
   成功返回 0，失败返回 -1。 */
int wlt_decode(const unsigned char *data, size_t len, int transparent, WltImage *out);

/* 释放 WltImage 内部内存。 */
void wlt_image_free(WltImage *img);

/* 将 WLT 数据直接转换为 BMP 数据（调用者用 free 释放 *out_bmp）。
   transparent 非 0 时不合成背景与平滑，输出 RGBA；灰度图始终输出单通道。
   成功返回 0，失败返回 -1。 */
int wlt_to_bmp(const unsigned char *data, size_t len, int transparent,
               unsigned char **out_bmp, size_t *out_len);

/* 将解码结果写成 BMP 文件（1/3 通道写 24 位，4 通道写 32 位 BGRA）。
   成功返回 0，失败返回 -1。 */
int wlt_save_bmp(const char *path, const WltImage *img);

#ifdef __cplusplus
}
#endif

#endif
