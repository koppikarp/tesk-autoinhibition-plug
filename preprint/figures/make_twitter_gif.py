#!/usr/bin/env python3
"""
Generate a clean, minimal, Swiss-editorial animated GIF explaining the TESK1/TESK2
C-terminal pseudosubstrate plug mechanism for Twitter/X.

Story:
  Beat 1: Human TESK2 kinase domain with an open Cofilin pocket and C-terminal 19-aa plug tail.
  Beat 2: The crimson 19-aa plug folds back into the Cofilin pocket and physically blocks Cofilin.
  Beat 3: Splits into two 4.5-us MD outcomes — TESK2 WT (93% locked, OFF) vs
          Plug mutant NFR->AAA (12% bound, Cofilin docks -> ~10x ON).
  Beat 4: Generous 4.8 s linger on final comparison before looping cleanly.
"""
import math
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

REPO = Path(__file__).resolve().parents[2]
OUT_GIF = REPO / "twitter" / "tesk_twitter_announcement.gif"
KEYFRAME_DIR = Path(
    "/Users/pratik/.gemini/antigravity/brain/321efa2a-1621-4118-86ac-090c07a28f5a/scratch/tesk_gif_keyframes"
)

# 2x supersampled -> crisp 1200x675 (16:9 Twitter native)
W, H = 1200, 675
S = 2
SW, SH = W * S, H * S
FONT_PATH = "/System/Library/Fonts/Helvetica.ttc"

# Crisp white + Swiss-editorial Okabe-Ito/Deep-Red inspired palette (zero gray boxes/lines)
BG = (255, 255, 255)
INK = (17, 24, 39)           # #111827 near-black primary text
SUB_INK = (51, 65, 85)       # #334155 secondary subtitle
KIN_FILL = (219, 234, 254)   # #DBEAFE clean sky-cobalt kinase body
KIN_LINE = (0, 114, 178)     # #0072B2 Okabe-Ito Blue stroke/text
PLUG_COL = (165, 15, 21)     # #A50F15 Deep Red primary accent (Plug)
PLUG_LT = (254, 226, 226)    # #FEE2E2 light crimson for released/ON text accent
COF_COL = (0, 158, 115)      # #009E73 Okabe-Ito Bluish Green (Cofilin)
COF_LT = (220, 252, 231)     # #DCFCE7 light emerald tint
EMERALD_FG = (21, 128, 61)   # #15803D crisp green status
WHITE = (255, 255, 255)


def font(size: int, style: str = "regular"):
    idx = {"regular": 0, "bold": 1, "italic": 2, "bold_italic": 3}[style]
    return ImageFont.truetype(FONT_PATH, size * S, index=idx)


def ease_out_cubic(t: float) -> float:
    t = max(0.0, min(1.0, t))
    return 1.0 - (1.0 - t) ** 3


def ease_in_out_cubic(t: float) -> float:
    t = max(0.0, min(1.0, t))
    return 4 * t * t * t if t < 0.5 else 1 - ((-2 * t + 2) ** 3) / 2


def lerp(a: float, b: float, t: float) -> float:
    return a + (b - a) * t


def blend(rgb, alpha: float, bg=BG):
    a = max(0.0, min(1.0, alpha))
    return tuple(int(round(bg[i] * (1.0 - a) + rgb[i] * a)) for i in range(3))


def draw_rrect(draw, x0, y0, x1, y1, r, fill, outline=None, width=0):
    if x1 - x0 < 2 or y1 - y0 < 2:
        return
    rr = min(r, (x1 - x0) / 2.0, (y1 - y0) / 2.0)
    draw.rounded_rectangle(
        [x0 * S, y0 * S, x1 * S, y1 * S],
        radius=rr * S,
        fill=fill,
        outline=outline,
        width=int(width * S) if width else 0,
    )


def draw_circle(draw, cx, cy, r, fill, outline=None, width=0):
    draw.ellipse(
        [(cx - r) * S, (cy - r) * S, (cx + r) * S, (cy + r) * S],
        fill=fill,
        outline=outline,
        width=int(width * S) if width else 0,
    )


def draw_text_centered(draw, cx, cy, text, fnt, fill):
    bbox = draw.textbbox((0, 0), text, font=fnt)
    tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
    draw.text((cx * S - tw / 2 - bbox[0], cy * S - th / 2 - bbox[1]), text, font=fnt, fill=fill)


def draw_text_left(draw, x, cy, text, fnt, fill):
    bbox = draw.textbbox((0, 0), text, font=fnt)
    th = bbox[3] - bbox[1]
    draw.text((x * S - bbox[0], cy * S - th / 2 - bbox[1]), text, font=fnt, fill=fill)


def draw_text_right(draw, x, cy, text, fnt, fill):
    bbox = draw.textbbox((0, 0), text, font=fnt)
    tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
    draw.text((x * S - tw - bbox[0], cy * S - th / 2 - bbox[1]), text, font=fnt, fill=fill)


def draw_bezier(draw, p0, p1, p2, color, width=4.0, steps=28):
    pts = []
    for i in range(steps + 1):
        u = i / steps
        x = (1 - u) ** 2 * p0[0] + 2 * (1 - u) * u * p1[0] + u ** 2 * p2[0]
        y = (1 - u) ** 2 * p0[1] + 2 * (1 - u) * u * p1[1] + u ** 2 * p2[1]
        pts.append((x * S, y * S))
    draw.line(pts, fill=color, width=int(round(width * S)), joint="curve")


def main():
    KEYFRAME_DIR.mkdir(parents=True, exist_ok=True)
    F_ROW_TITLE = font(24, "bold_italic")
    F_ROW_SUB = font(14, "regular")
    F_KIN = font(21, "bold")
    F_PLUG = font(16, "bold")
    F_COF = font(15, "bold")
    F_POCKET = font(14, "bold")
    F_STAT_BIG = font(22, "bold")
    F_STAT_SUB = font(15, "bold")
    F_TAG = font(15, "bold")

    def draw_mechanism_row(
        draw,
        cy: float,
        scale: float,
        row_label: str,
        row_sub: str,
        kinase_alpha: float,
        plug_pos: tuple,       # (cx, cy) of plug capsule center
        plug_rot_mode: str,    # "horiz" or "pocket"
        plug_alpha: float,
        plug_label: str,
        cof_cx: float,
        cof_cy: float,
        cof_alpha: float,
        pocket_lbl_alpha: float,
        status_big: str,
        status_sub: str,
        status_col: tuple,
        status_alpha: float,
        blocked_badge_alpha: float = 0.0,
        tether_broken: bool = False,
    ):
        if kinase_alpha <= 0.01:
            return

        # Core kinase block geometry
        kx0 = 325.0
        kw = 250.0 * scale
        kh = 132.0 * scale
        kx1 = kx0 + kw
        ky0 = cy - kh / 2.0
        ky1 = cy + kh / 2.0
        pocket_r = 44.0 * scale
        pocket_cx = kx1 - 2.0

        # Left label (Gene / Variant)
        if row_label:
            draw_text_right(draw, kx0 - 28, cy - (9 if row_sub else 0), row_label, F_ROW_TITLE, blend(INK, kinase_alpha))
        if row_sub:
            draw_text_right(draw, kx0 - 28, cy + 16, row_sub, F_ROW_SUB, blend(SUB_INK, kinase_alpha))

        # Kinase body + crisp semicircular cleft notch carved out on the right side
        draw_rrect(draw, kx0, ky0, kx1, ky1, 20 * scale, fill=blend(KIN_FILL, kinase_alpha),
                   outline=blend(KIN_LINE, kinase_alpha), width=2.5 * scale)
        # White cutout for substrate cleft pocket
        draw_circle(draw, pocket_cx + 4 * scale, cy, pocket_r, fill=BG)
        # Crisp cobalt arc lining the inside of the pocket
        arc_box = [
            (pocket_cx + 4 * scale - pocket_r) * S,
            (cy - pocket_r) * S,
            (pocket_cx + 4 * scale + pocket_r) * S,
            (cy + pocket_r) * S,
        ]
        draw.arc(arc_box, start=95, end=265, fill=blend(KIN_LINE, kinase_alpha), width=int(round(2.5 * S * scale)))

        # Kinase interior text shifted slightly left away from notch
        draw_text_centered(draw, kx0 + (kw - pocket_r) * 0.48, cy, "Kinase", F_KIN, blend(KIN_LINE, kinase_alpha))

        if pocket_lbl_alpha > 0.01:
            draw_text_left(draw, kx1 + 14, cy, "Cofilin cleft", F_POCKET, blend(KIN_LINE, pocket_lbl_alpha * kinase_alpha))

        # Determine plug capsule size first so tether meets bottom edge cleanly
        px, py = plug_pos
        if plug_rot_mode == "pocket":
            pw, ph = 54.0 * scale, 58.0 * scale
        else:
            pw, ph = 86.0 * scale, 40.0 * scale

        # Smooth C-terminal linker tether from bottom-right of Kinase to bottom edge of Plug
        if plug_alpha > 0.01:
            anchor = (kx1 - 24 * scale, ky1 - 2 * scale)
            end_pt = (px, py + ph / 2.0 - 1.5 * scale)
            ctrl_y = max(anchor[1], end_pt[1]) + 26 * scale
            ctrl = ((anchor[0] + end_pt[0]) / 2.0 + 12 * scale, ctrl_y)
            tether_col = blend(KIN_LINE, plug_alpha * (0.45 if tether_broken else 0.78))
            draw_bezier(draw, anchor, ctrl, end_pt, color=tether_col, width=3.2 * scale)

        # Teal Cofilin circle (generous radius so "Cofilin" fits cleanly with padding)
        if cof_alpha > 0.01:
            cr = 38.0 * scale
            draw_circle(draw, cof_cx, cof_cy, cr, fill=blend(COF_COL, cof_alpha),
                        outline=blend(WHITE, cof_alpha), width=2.0)
            draw_text_centered(draw, cof_cx, cof_cy, "Cofilin", F_COF, blend(WHITE, cof_alpha))

        # Crimson 19-aa Plug capsule
        if plug_alpha > 0.01:
            draw_rrect(draw, px - pw / 2.0, py - ph / 2.0, px + pw / 2.0, py + ph / 2.0,
                       14 * scale, fill=blend(PLUG_COL, plug_alpha))
            draw_text_centered(draw, px, py, plug_label, F_PLUG, blend(WHITE, plug_alpha))

        # Optional transient "Blocked!" callout in Beat 2
        if blocked_badge_alpha > 0.01:
            draw_text_centered(draw, cof_cx, cof_cy - 54, "Blocked", F_TAG, blend(PLUG_COL, blocked_badge_alpha))

        # Right-hand crisp status text
        if status_alpha > 0.01:
            sx = 835.0
            draw_text_left(draw, sx, cy - 11, status_big, F_STAT_BIG, blend(status_col, status_alpha))
            if status_sub:
                draw_text_left(draw, sx, cy + 16, status_sub, F_STAT_SUB, blend(SUB_INK, status_alpha))

    def render_frame(t: float) -> Image.Image:
        img = Image.new("RGB", (SW, SH), BG)
        draw = ImageDraw.Draw(img)

        if t >= 12.9:
            return img.resize((W, H), Image.Resampling.LANCZOS)
        global_fade = 1.0 if t < 12.4 else max(0.0, 1.0 - (t - 12.4) / 0.5)

        # Beat timing:
        # 0.0 - 0.8s : Center Kinase + open tail plug appear
        # 0.8 - 2.0s : Calm hold on open tail + "Cofilin cleft"
        # 2.0 - 3.0s : Crimson plug swings cleanly into Cofilin cleft
        # 3.1 - 4.0s : Teal Cofilin approaches from right, bumps at x=642, rebounds gently to x=755
        # 4.0 - 5.0s : Hold on blocked state
        # 5.0 - 6.0s : Glide up to Row 1 (TESK2 WT, cy=205) while Row 2 (NFR->AAA, cy=470) enters
        # 6.0 - 6.9s : Row 2 plug detaches downward & Cofilin glides cleanly into the open pocket
        # 6.9 - 7.5s : Right-hand quantitative statuses fade in
        # 7.5 - 12.4s: Calm 4.9 s linger on final comparison

        intro_a = ease_out_cubic(t / 0.65)
        split_p = ease_in_out_cubic((t - 5.0) / 0.95)
        cy1 = lerp(330.0, 202.0, split_p)
        sc1 = lerp(1.0, 0.86, split_p)

        # Plug swing in Beat 2 (t = 2.0 -> 3.0s)
        dock_p = ease_in_out_cubic((t - 2.0) / 1.0)
        # Before split, open plug sits at (695, cy1 + 52), docked sits inside pocket at (kx1 - 12*sc1, cy1)
        kx1_cur = 330.0 + 250.0 * sc1
        pocket_plug_x = kx1_cur - 13.0 * sc1
        open_plug_x, open_plug_y = 695.0, cy1 + 52.0
        arc_lift = math.sin(dock_p * math.pi) * 38.0
        p1_x = lerp(open_plug_x, pocket_plug_x, dock_p)
        p1_y = lerp(open_plug_y, cy1, dock_p) + arc_lift * 0.4
        p1_mode = "horiz" if dock_p < 0.6 else "pocket"
        p1_lbl = "19-aa plug" if dock_p < 0.6 else "Plug"

        # Cofilin arrival & rebound in Beat 2 (t = 3.1 -> 4.2s)
        cof_in = ease_out_cubic((t - 3.1) / 0.55)
        # Rebound phase (t = 3.65 -> 4.25s)
        bounce_p = ease_in_out_cubic((t - 3.65) / 0.55)
        cof1_x = lerp(890.0, 650.0, cof_in)
        if t > 3.65:
            cof1_x = lerp(650.0, 745.0, bounce_p)
        cof1_a = ease_out_cubic((t - 3.05) / 0.3)

        pocket_lbl_a = max(0.0, 1.0 - dock_p * 1.8) * intro_a
        blocked_a = ease_out_cubic((t - 3.65) / 0.25) * (1.0 - ease_in_out_cubic((t - 4.95) / 0.4))

        # Status labels fade in after split settles
        stat_a = ease_out_cubic((t - 6.9) / 0.45)

        r1_lbl = "TESK2" if split_p < 0.5 else "TESK2 WT"
        r1_sub = "Kinase + tail" if split_p < 0.5 else "4.5 \u03bcs MD"

        draw_mechanism_row(
            draw,
            cy=cy1,
            scale=sc1,
            row_label=r1_lbl,
            row_sub=r1_sub,
            kinase_alpha=intro_a * global_fade,
            plug_pos=(p1_x, p1_y),
            plug_rot_mode=p1_mode,
            plug_alpha=intro_a * global_fade,
            plug_label=p1_lbl,
            cof_cx=cof1_x,
            cof_cy=cy1,
            cof_alpha=cof1_a * global_fade,
            pocket_lbl_alpha=pocket_lbl_a,
            status_big="93% locked",
            status_sub="Autoinhibited (OFF)",
            status_col=EMERALD_FG,
            status_alpha=stat_a * global_fade,
            blocked_badge_alpha=blocked_a * global_fade,
        )

        # Row 2: Mutant NFR->AAA (enters t = 5.45 -> 6.1s)
        r2_in = ease_out_cubic((t - 5.45) / 0.6)
        if r2_in > 0.01:
            cy2 = lerp(496.0, 468.0, r2_in)
            sc2 = 0.86
            kx1_2 = 330.0 + 250.0 * sc2
            # Plug starts in pocket then pops down/out (6.05 -> 6.85s)
            rel_p = ease_in_out_cubic((t - 6.05) / 0.8)
            p2_x = lerp(kx1_2 - 13.0 * sc2, 650.0, rel_p)
            p2_y = lerp(cy2, cy2 + 78.0, rel_p)
            p2_mode = "pocket" if rel_p < 0.4 else "horiz"
            # Cofilin glides straight into the pocket as soon as plug leaves (6.2 -> 7.0s)
            dock_cof = ease_in_out_cubic((t - 6.2) / 0.8)
            cof2_x = lerp(745.0, kx1_2 - 7.0 * sc2, dock_cof)

            draw_mechanism_row(
                draw,
                cy=cy2,
                scale=sc2,
                row_label="NFR>AAA",
                row_sub="Plug mutant",
                kinase_alpha=r2_in * global_fade,
                plug_pos=(p2_x, p2_y),
                plug_rot_mode=p2_mode,
                plug_alpha=r2_in * global_fade,
                plug_label="Mutant" if rel_p > 0.5 else "Plug",
                cof_cx=cof2_x,
                cof_cy=cy2,
                cof_alpha=r2_in * global_fade,
                pocket_lbl_alpha=0.0,
                status_big="12% bound",
                status_sub="Cofilin docks (~10\u00d7 ON)",
                status_col=PLUG_COL,
                status_alpha=stat_a * global_fade,
                tether_broken=(rel_p > 0.6),
            )

        return img.resize((W, H), Image.Resampling.LANCZOS)

    # Save 4 keyframes for visual verification
    for fname, kt in [
        ("beat1_open.png", 1.3),
        ("beat2_blocked.png", 4.3),
        ("beat3_releasing.png", 6.4),
        ("beat4_final.png", 9.0),
    ]:
        render_frame(kt).save(KEYFRAME_DIR / fname)

    FPS = 24
    DT = 1.0 / FPS
    frames, durations_ms = [], []

    def add_anim(t0, t1):
        n = max(1, int(round((t1 - t0) * FPS)))
        for k in range(n):
            frames.append(render_frame(t0 + k * DT))
            durations_ms.append(int(round(1000.0 / FPS)))

    def add_hold(ta, ms):
        frames.append(render_frame(ta))
        durations_ms.append(ms)

    add_anim(0.0, 0.75)
    add_hold(1.3, 1250)
    add_anim(2.0, 4.3)
    add_hold(4.3, 950)
    add_anim(5.0, 7.45)
    add_hold(9.0, 4800)
    add_anim(12.4, 12.95)
    add_hold(13.1, 350)

    sample_strips = [render_frame(t) for t in (1.3, 4.3, 9.0)]
    comp = Image.new("RGB", (W, H * len(sample_strips) + 40), BG)
    for i, im in enumerate(sample_strips):
        comp.paste(im, (0, i * H))
    sw = ImageDraw.Draw(comp)
    for j, col in enumerate([INK, SUB_INK, KIN_FILL, KIN_LINE, PLUG_COL, COF_COL, EMERALD_FG, WHITE]):
        sw.rectangle([j * 150, H * len(sample_strips), (j + 1) * 150, H * len(sample_strips) + 40], fill=col)
    pal_img = comp.quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    q_frames = [fr.quantize(palette=pal_img, dither=Image.Dither.NONE) for fr in frames]

    OUT_GIF.parent.mkdir(parents=True, exist_ok=True)
    q_frames[0].save(
        OUT_GIF,
        save_all=True,
        append_images=q_frames[1:],
        duration=durations_ms,
        loop=0,
        optimize=True,
    )
    print(f"Wrote {OUT_GIF} ({OUT_GIF.stat().st_size / 1024:.1f} KB, {len(q_frames)} frames, {sum(durations_ms)/1000:.2f}s)")


if __name__ == "__main__":
    main()
