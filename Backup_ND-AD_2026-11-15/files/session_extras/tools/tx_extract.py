import json, sys, re, base64, os
src, out, shots = sys.argv[1:4]
EMAIL = re.compile(r"[\w.+-]+@[\w-]+\.[\w.-]+")
def clean(t):
    t = re.sub(r"<system-reminder>.*?</system-reminder>", "", t, flags=re.S)
    t = EMAIL.sub("[ایمیل حذف شد]", t)
    return t.strip()
rows = []; nimg = 0
for l in open(src):
    try: d = json.loads(l)
    except Exception: continue
    if d.get("isSidechain"): continue
    t = d.get("type"); ts = (d.get("timestamp") or "")[:16].replace("T", " ")
    if t == "user":
        ct = d.get("message", {}).get("content")
        if isinstance(ct, str):
            txt = clean(ct)
            if not txt: continue
            kind = "خلاصهٔ خودکار سیستم (فشرده‌سازی مکالمه)" if d.get("isCompactSummary") or txt.startswith("This session is being continued") else "کاربر"
            rows.append((ts, kind, txt))
        else:
            parts = []
            for b in ct:
                if b.get("type") == "text":
                    x = clean(b.get("text", ""))
                    if x: parts.append(x)
                elif b.get("type") == "image":
                    nimg += 1; s = b.get("source", {})
                    ext = (s.get("media_type") or "image/png").split("/")[-1]
                    name = f"screenshot_{nimg:02d}_{ts.replace(' ', '_').replace(':', '')}.{ext}"
                    if s.get("type") == "base64" and s.get("data"):
                        open(os.path.join(shots, name), "wb").write(base64.b64decode(s["data"])); parts.append(f"[تصویر پیوست: files/uploads/screenshots/{name}]")
                    else: parts.append("[تصویر پیوست: در فایل مکالمه ذخیره نشده]")
            if parts:
                txt = "\n".join(parts)
                kind = "خلاصهٔ خودکار سیستم (فشرده‌سازی مکالمه)" if txt.startswith("This session is being continued") else "کاربر"
                rows.append((ts, kind, txt))
    elif t == "assistant":
        for b in d.get("message", {}).get("content", []):
            if b.get("type") == "text" and b.get("text", "").strip():
                rows.append((ts, "دستیار", clean(b["text"])))
with open(out, "w", encoding="utf-8") as h:
    h.write("# متن پیام‌های سشن (استخراج خودکار)\n\nاین فایل به‌صورت خودکار از فایل ثبت‌شدهٔ مکالمه ساخته شده است: پیام‌های کاربر و پاسخ‌های متنی دستیار، به ترتیب زمان (ساعت‌ها UTC).\n"
            "خروجی ابزارها، فکرهای میانی دستیار و یادآورهای سیستم حذف شده‌اند. آدرس‌های ایمیل پاک شده‌اند.\n\n")
    for ts, kind, txt in rows:
        h.write(f"\n---\n\n### {kind} — {ts}\n\n{txt}\n")
import collections
print(collections.Counter(k for _, k, _ in rows), "images", nimg, rows[0][0], rows[-1][0])
