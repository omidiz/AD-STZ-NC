"""Append the section added by Hossein Omidi to the supervisor's RNA_SEQ.docx (unpacked dir given as argv[1]).
Nothing of the original is removed or changed: two comment markers are placed around the original SRR4238606 / SRR4238608 runs,
and the new section (blue text, shaded title box) is inserted just before the final w:sectPr."""
import re, sys
from xml.sax.saxutils import escape

DOC = sys.argv[1] + "/word/document.xml"
x = open(DOC, encoding="utf8").read()

# ---- 1. comment markers on the two swapped labels (text of the original runs untouched) ----
for cid, srr in [(0, "SRR4238606"), (1, "SRR4238608")]:
    run = re.search(r"<w:r>(?:(?!</w:r>).)*<w:t>" + srr + r"</w:t></w:r>", x, re.S)
    assert run and x.count(srr) == 1, srr
    r = run.group(0)
    x = x.replace(r, f'<w:commentRangeStart w:id="{cid}"/>{r}<w:commentRangeEnd w:id="{cid}"/>'
                     f'<w:r><w:rPr><w:rStyle w:val="CommentReference"/></w:rPr><w:commentReference w:id="{cid}"/></w:r>', 1)

# ---- 2. the new section ----
BLUE, DARK, FILL, HEAD = "1F4E79", "1F4E79", "DEEAF6", "BDD7EE"
LAT = re.compile(r"([A-Za-z0-9][A-Za-z0-9 .,:;/()+\-_|'%&≥×*=]*[A-Za-z0-9)%]|[A-Za-z0-9])")


def runs(text, size=22, bold=False, color=BLUE):
    """Persian and Latin parts as separate runs (Latin without w:rtl), font B Nazanin / Times New Roman."""
    out, pos = [], 0
    parts = []
    for m in LAT.finditer(text):
        if m.start() > pos:
            parts.append((text[pos:m.start()], True))
        parts.append((m.group(0), False)); pos = m.end()
    if pos < len(text):
        parts.append((text[pos:], True))
    for t, rtl in parts:
        rpr = (f'<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="B Nazanin"/>' + ("<w:b/><w:bCs/>" if bold else "")
               + f'<w:color w:val="{color}"/><w:sz w:val="{size}"/><w:szCs w:val="{size + 2}"/>' + ("<w:rtl/>" if rtl else "")
               + '<w:lang w:bidi="fa-IR"/>')
        out.append(f'<w:r><w:rPr>{rpr}</w:rPr><w:t xml:space="preserve">{escape(t)}</w:t></w:r>')
    return "".join(out)


def para(text="", size=22, bold=False, color=BLUE, jc="both", before=0, after=80, shade=None, box=False, keep=False, page_break=False):
    ppr = "<w:keepNext/>" if keep else ""
    if page_break:
        ppr += "<w:pageBreakBefore/>"
    if box:
        ppr += (f'<w:pBdr><w:top w:val="single" w:sz="12" w:space="4" w:color="{BLUE}"/><w:left w:val="single" w:sz="12" w:space="4" w:color="{BLUE}"/>'
                f'<w:bottom w:val="single" w:sz="12" w:space="4" w:color="{BLUE}"/><w:right w:val="single" w:sz="12" w:space="4" w:color="{BLUE}"/></w:pBdr>')
    if shade:
        ppr += f'<w:shd w:val="clear" w:color="auto" w:fill="{shade}"/>'
    ppr += f'<w:bidi/><w:spacing w:before="{before}" w:after="{after}"/>' + (f'<w:jc w:val="{jc}"/>' if jc else "")
    return f"<w:p><w:pPr>{ppr}</w:pPr>{runs(text, size, bold, color) if text else ''}</w:p>"


def table(header, rows, widths, size=18):
    tw = sum(widths)
    b = "".join(f'<w:{s} w:val="single" w:sz="4" w:space="0" w:color="8EAADB"/>' for s in ("top", "left", "bottom", "right", "insideH", "insideV"))
    xml = (f'<w:tbl><w:tblPr><w:bidiVisual/><w:tblW w:w="{tw}" w:type="dxa"/><w:tblBorders>{b}</w:tblBorders>'
           f'<w:tblLayout w:type="fixed"/><w:tblCellMar><w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/></w:tblCellMar></w:tblPr>'
           f'<w:tblGrid>{"".join(f"<w:gridCol w:w=\"{w}\"/>" for w in widths)}</w:tblGrid>')

    def cell(text, w, head):
        shd = f'<w:shd w:val="clear" w:color="auto" w:fill="{HEAD if head else "FFFFFF"}"/>'
        ps = "".join(para(t, size=size, bold=head, color=DARK, jc=None, after=20) for t in str(text).split("\n"))  # start-aligned (right)
        return f'<w:tc><w:tcPr><w:tcW w:w="{w}" w:type="dxa"/>{shd}</w:tcPr>{ps}</w:tc>'

    xml += '<w:tr><w:trPr><w:tblHeader/></w:trPr>' + "".join(cell(h, w, True) for h, w in zip(header, widths)) + "</w:tr>"
    for r in rows:
        xml += "<w:tr><w:trPr><w:cantSplit/></w:trPr>" + "".join(cell(c, w, False) for c, w in zip(r, widths)) + "</w:tr>"
    return xml + "</w:tbl>" + para("", after=60)


H = lambda t: para(t, size=26, bold=True, color=DARK, before=200, after=80, keep=True)
P = lambda t: para(t, size=22)
N = lambda t: para(t, size=22, after=60)

body = []
body.append(para("بخش افزوده‌شده توسط حسین امیدی", size=32, bold=True, color=DARK, jc="center", before=0, after=40, shade=FILL, box=True, page_break=True))
body.append(para("۱۰ نوامبر ۲۰۲۶ (۱۹ آبان ۱۴۰۵)", size=20, color=DARK, jc="center", after=40, shade=FILL, box=True))
body.append(para("همهٔ مطالب این بخش (به رنگ آبی) توسط حسین امیدی اضافه شده است. محتوای اصلی فایل بدون هیچ تغییری در صفحه‌های قبل باقی مانده است. "
                 "دو نکته هم به شکل «کامنت» کنار دو شمارهٔ SRR در جدول اصلی گذاشته شده است.", size=20, color=DARK, jc="both", after=200, shade=FILL, box=True))

body.append(H("۱. اصلاح و تکمیل جدول فعلی (از روی اطلاعات پایگاه‌های داده)"))
body.append(table(
    ["پروژه", "شمارهٔ GEO / منبع", "نکتهٔ اصلاحی یا تکمیلی"],
    [["PRJNA1533848", "—",
      "در پایگاه ۵ نمونه در هر گروه هست (نه ۳)، در چهار بافت HIP، PFC، SN و جسم مخطط (CPU).\n"
      "گروه‌های ترک (NW در برابر SW، ۵ در برابر ۶) در شش بافت هست (به‌اضافهٔ NAc و VTA).\n"
      "نیکوتین مزمن در قالب آزمون CPP؛ دوز و مدت گزارش نشده است.\n"
      "پروژهٔ همراه: PRJNA1521358 (NAc و VTA همین حیوان‌ها)."],
     ["PRJNA1231526", "GSE291083",
      "هیپوکامپ: فقط یک تزریق نیکوتین (0.2 mg/kg) و بافت ۲۴ ساعت بعد گرفته شده است (مواجههٔ حاد).\n"
      "بخش PFC مقایسهٔ LPS با سالین است، نه نیکوتین.\n"
      "در پایگاه ۶ نمونه در هر گروه هست."],
     ["PRJNA1177499", "GSE280272",
      "بافت: هستهٔ اکومبنس (NAc)؛ نیکوتین ۴ روزه.\n"
      "۴ در برابر ۴ نمونه (به‌علاوهٔ گروه‌های کافئین و آرکولین)."],
     ["PRJNA1175674", "PMID 39574597 (smokingMouse)",
      "بافت: قشر پیشانی موش ماده.\n"
      "۱۱ در برابر ۱۲ (نیکوتین) و ۱۲ در برابر ۱۲ (دود).\n"
      "جدول پردازش‌شده در بستهٔ smokingMouse (Bioconductor) هم هست."],
     ["PRJNA873087", "GSE211983",
      "بافت: PFC در ۱۱ ماهگی؛ نیکوتین در آب آشامیدنی به مدت ۳ ماه.\n"
      "۴ نمونه در هر گروه (DKO با نیکوتین: ۳).\n"
      "PS1/2 cDKO مدل تخریب عصبی است و پلاک آمیلوئید ندارد."],
     ["PRJNA480998", "GSE117069",
      "بافت‌ها: IPN، MHb و NAc. گروه‌ها: نیکوتین ۶ هفته، ترک ۴۸ ساعته و ترک ۴ هفته‌ای؛ ۵ در برابر ۵.\n"
      "mRNA و miRNA از همان نمونه‌ها گرفته شده است."],
     ["PRJNA342656", "GSE86828",
      "بافت: هیپوکامپ موش APP/PS1 در ۷ و ۱۸ ماهگی؛ نیکوتین با مینی‌پمپ ۱۴ روزه.\n"
      "در ستون ۱۸ ماهه دو برچسب جابه‌جاست: SRR4238606 سالین است و SRR4238608 نیکوتین.\n"
      "این مطالعه گروه موش سالم (WT) ندارد."]],
    [1700, 1900, 5760]))

body.append(H("۲. دادهٔ خام موش در پایگاه‌های دیگر"))
body.append(table(
    ["مطالعه", "پایگاه", "بافت و گروه‌ها", "نوع داده"],
    [["PRJNA1521358", "SRA", "VTA و NAc، نیکوتین (CPP)، ۵ در برابر ۵", "FASTQ"],
     ["PRJDB17923", "DDBJ (ژاپن)", "mPFC، نیکوتین ۱۸ روزه (و بازوی ۳ روزه)، ۶ در برابر ۶", "FASTQ و جدول شمارش"],
     ["GSE181547", "GEO", "NAc، نیکوتین مزمن و ترک، ۱۲ در برابر ۱۱", "آرایه (CEL)"],
     ["PRJNA910147", "SRA", "کل مغز، ۳ در برابر ۳", "FASTQ"],
     ["GSE115188", "GEO و SRA", "کل مغز، ۴ در برابر ۴", "FASTQ و جدول شمارش"],
     ["eLife 24771", "ضمیمهٔ مقاله", "هیپوکامپ، ترک نیکوتین، ۸ در برابر ۷", "جدول مقادیر (بدون فایل خام)"],
     ["CRA016632، PRJCA018156", "GSA (چین)", "VTA، تک‌هسته‌ای (CPP و خودتجویزی)", "FASTQ"],
     ["GSE280738، GSE107962", "GEO", "جسم مخطط و مغز", "miRNA"]],
    [2100, 1500, 3760, 2000]))
body.append(P("موش صحرایی (در صورت تمایل):"))
body.append(table(
    ["مطالعه", "پایگاه", "بافت و گروه‌ها"],
    [["GSE47474", "SRA", "هیپوکامپ، PFC و جسم مخطط؛ ۱۲ در برابر ۱۲ (به‌علاوهٔ گروه HIV-1Tg)"],
     ["GSE157726", "GEO و SRA", "VTA و NAc (core و shell)؛ ۱۶ در برابر ۱۶"],
     ["CRA007157", "GSA", "NAc، خودتجویزی نیکوتین، ۷ در برابر ۷"],
     ["PRJCA024389، PRJCA074229", "GSA", "PVN و هیپوکامپ"]],
    [2400, 1500, 5460]))
body.append(P("مدل‌های آلزایمر: برای مقایسهٔ نیکوتین و آلزایمر به داده‌های «مدل آلزایمر در برابر موش سالم» هم نیاز است. "
              "در جستجو صدها مطالعه از این نوع پیدا شده است (آمیلوئید، تاو، ICV-STZ و غیره)، بیشتر در هیپوکامپ و قشر مغز."))

body.append(H("۳. پیشنهادها دربارهٔ روش تحلیل"))
for t in ["۱. از همهٔ نمونه‌های موجود هر گروه استفاده شود، تا قدرت آماری بیشتر شود.",
          "۲. هر بافت جداگانه تحلیل شود؛ مقایسهٔ نیکوتین و آلزایمر فقط در یک بافت مشترک انجام شود.",
          "۳. شمارش ژن‌ها: اگر سرور حداقل ۳۲ گیگ رم دارد، STAR و featureCounts؛ در غیر این صورت salmon، که رم کم لازم دارد، سریع‌تر است و در سطح ژن نتیجهٔ هم‌ارز می‌دهد. برای همهٔ مطالعه‌ها یک ژنوم مرجع یکسان (GRCm39 / Ensembl) استفاده شود.",
          "۴. تحلیل تفاوت بیان با DESeq2، و limma-voom برای سنجش پایداری نتایج.",
          "۵. با نمونهٔ کم و اثر ضعیف نیکوتین، آستانهٔ تغییر دست‌کم دو برابری (قدر مطلق log2FC حداقل ۱) ممکن است تقریباً هیچ ژنی باقی نگذارد. پیشنهاد می‌شود کنار نمودار ون، از یک آزمون آماری همپوشانی (conjunction با کنترل FDR) استفاده شود.",
          "۶. WGCNA حداقل حدود ۱۵ نمونه لازم دارد. پیشنهاد می‌شود ماژول‌ها روی داده‌های بزرگ آلزایمر ساخته شوند و بعد اثر نیکوتین روی آن‌ها سنجیده شود.",
          "۷. PRJNA480998 داده‌های جفت mRNA و miRNA دارد و برای تحلیل miRNA مناسب است.",
          "۸. ROSMAP: دسترسی کنترل‌شده است و برای مؤسسه‌های ایرانی ممکن است محدود باشد؛ تعداد سیگاری‌های فعلی در آن هم احتمالاً کم است. جایگزین: داده‌های باز انسانی در GEO."]:
    body.append(N(t))

body.append(H("۴. پرسش‌ها"))
for t in ["۱. آیا روش مصرف نیکوتین در PRJNA1533848 یا مقالهٔ مرتبط با آن را می‌دانید؟",
          "۲. آیا دلیل خاصی برای انتخاب ۳ نمونه از هر گروه وجود دارد؟",
          "۳. آیا PS1/2 cDKO را مدل آلزایمر حساب کنیم؟",
          "۴. آیا تحلیل ceRNA مدنظر است؟ (این تحلیل دادهٔ lncRNA لازم دارد.)",
          "۵. آیا به ROSMAP دسترسی داریم؟",
          "۶. آیا داده‌های موش صحرایی هم وارد شوند؟",
          "۷. آیا تحلیل «اثر نیکوتین در موش آلزایمری» (GSE86828 و GSE211983) هم انجام شود؟",
          "۸. مقالهٔ مروری فقط مرور نظام‌مند باشد، یا مرور به‌همراه بازتحلیل؟",
          "۹. برای مقالهٔ مروری یک داور دوم برای بررسی غربالگری لازم است؛ آیا خانم شیرین یا خانم سمیرا می‌توانند؟",
          "۱۰. تقسیم کار بین اعضا چگونه باشد؟ (برای نمونه: پردازش داده‌ها، داوری دوم، داده‌های انسانی و ROSMAP)"]:
    body.append(N(t))

new = "".join(body)
i = x.rfind("<w:sectPr")
assert x.count("<w:sectPr") == 1 and i > 0
x = x[:i] + new + x[i:]
open(DOC, "w", encoding="utf8").write(x)
print("section added:", len(new), "chars")
