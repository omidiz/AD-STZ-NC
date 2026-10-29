"""Protocol v1.6 = v1.5 + rules D-24 to D-29 (researcher decisions, 29 October 2026). Each edit must match exactly once."""
import os
HERE = os.path.dirname(os.path.abspath(__file__)) + "/"

def apply(src, dst, edits):
    t = open(HERE + src, encoding="utf-8").read()
    for old, new in edits:
        n = t.count(old)
        assert n == 1, (dst, n, old[:80])
        t = t.replace(old, new)
    open(HERE + dst, "w", encoding="utf-8").write(t)

def append(old, add):  # keep old text, add after it
    return (old, old + add)

EN = [
 ("<title>ND–AD Research Protocol v1.5 (EN)</title>", "<title>ND–AD Research Protocol v1.6 (EN)</title>"),
 ("Version 1.5 — final merged text + miRNA + dependence tiers + rules D-20 to D-23, 28 October 2026",
  "Version 1.6 — final merged text + miRNA + dependence tiers + rules D-20 to D-29, 29 October 2026"),
 append("Rodent: continuous or at least daily administration for ≥7 days (minipump, drinking water, vapour, daily injections) without measured withdrawal",
        ". Borderline R-2 (flagged; D-26): daily administration for 3–6 days, or ≥7 days on a 5-days-a-week schedule. With less than 7 days of exposure, "
        "measured withdrawal does not raise the tier above borderline R-2"),
 ("<td>Rodent: acute, &lt;7 days, intermittent less than daily, or CPP only</td>",
  "<td>Rodent: intermittent less than daily (other than the 5-days-a-week rule above), or CPP only. Acute exposure only (a single dose or a few "
  "doses within at most 2 days) is excluded (D-26; exclusion code X14)</td>"),
 append("restrict the rodent nicotine signature to R-1 and R-2, and the human signature to H-1 where data exist.",
        " Borderline R-2 studies stay in the main signature with a flag; the sensitivity analysis with exposure ≥7 days (9.14) removes them."),
 append("Seeding inside a tau-transgenic line belongs to the tau class of that line.",
        " Human tau overexpressed with a viral vector (AAV) belongs to the tau class; an App knock-in crossed with a humanised MAPT knock-in "
        "(wild-type human tau) belongs to the combined class (D-29). Risk-gene knock-ins alone (e.g. APOE4, Trem2-R47H) are not an AD-model class."),
 ("separate classes — repeated (more than one day or continuous, no minimum number of days), withdrawal (documented cessation protocol), "
  "self-administration/voluntary intake, CPP, and acute (exploratory only). Age is not an inclusion criterion.",
  "separate classes — repeated (daily or continuous for at least 3 days; D-26), withdrawal (documented cessation protocol), "
  "self-administration/voluntary intake, and CPP. Acute exposure only (a single dose or a few doses within at most 2 days) is excluded (D-26). "
  "Age is not an inclusion criterion."),
 append("are not new units. Four direction patterns",
        ""),  # placeholder (kept unchanged; D-27 sentence added below)
 append("whether a change is beneficial.</p>",
        "\n<p>In multiplexed single-cell designs in which each group has its own lane or library, the group effect cannot be separated from the "
        "lane; such data are used in sensitivity analyses only (D-27).</p>"),
 append("cross-region comparisons are exploratory only.",
        " Exception (D-24): in rodents, the frontal subregions (frontal cortex, PFC, mPFC) are analysed as separate cells (primary); in addition, a "
        "pre-registered \"frontal-cortex family\" meta-analysis combines them, with tissue as a moderator and leave-one-tissue-out, and is reported "
        "as exploratory."),
 append("complete confounding with batch, comorbidity or another intervention is not assumed to be solvable.",
        " Exceptions: D-27 (group = lane in single-cell designs; sensitivity only) and D-28 (two rodent nicotine studies with possible "
        "group–batch confounding, CRA016632 and GSE59927, kept with a BATCH flag)."),
 append("plus a random 20% of excluded records; if not feasible, the actual scope is reported.",
        " Status on 29 October 2026: no second reviewer is available; Screens 1–3 were done by one reviewer, with the reason for every decision "
        "recorded. If no second reviewer joins, this is reported as a limitation."),
 ("funding and conflicts of interest (including the tobacco industry);",
  "funding and conflicts of interest (including the tobacco industry; recorded and reported, with no separate sensitivity analysis "
  "excluding them, D-25);"),
 ("in rodents exposure ≥7 days, adults only", "in rodents exposure ≥7 days (removes borderline R-2), without BATCH-flagged studies (D-27, D-28), adults only"),
 ("<td>No minimum; repeated = more than one day or continuous; separate classes</td><td>Fixed (from earlier project)</td>",
  "<td>No minimum; repeated = more than one day or continuous; separate classes</td><td>Amended by D-26</td>"),
 ("<td>Included, borderline and 20% of excluded records</td><td>To arrange with supervisor</td>",
  "<td>Included, borderline and 20% of excluded records</td><td>None available yet (29 Oct 2026); limitation if none</td>"),
 append("with its own analysis cell</td><td>Fixed</td></tr>\n</tbody>",
        ""),  # placeholder
]
# decision-log rows: insert after the D-23 row
EN_ROWS = """<tr><td class="num">D-24</td><td>Rodent frontal cortex</td><td>Frontal cortex, PFC and mPFC as separate cells (primary) plus a pre-registered "frontal-cortex family" meta-analysis (exploratory)</td><td>Fixed</td></tr>
<tr><td class="num">D-25</td><td>Tobacco industry</td><td>Links to the tobacco industry are recorded and reported; no separate sensitivity analysis without these studies</td><td>Fixed (proposal not adopted)</td></tr>
<tr><td class="num">D-26</td><td>Tier boundaries</td><td>3–6 days of daily nicotine, and 5-days-a-week schedules, = borderline R-2 (flagged); acute exposure only is excluded (code X14)</td><td>Fixed</td></tr>
<tr><td class="num">D-27</td><td>Lane = group</td><td>Multiplexed single-cell designs with a separate lane or library per group = sensitivity analyses only</td><td>Fixed</td></tr>
<tr><td class="num">D-28</td><td>Batch confounding</td><td>CRA016632 and GSE59927 kept with a BATCH flag (exception to 6.1); sensitivity analysis without BATCH-flagged studies</td><td>Fixed</td></tr>
<tr><td class="num">D-29</td><td>Model classes</td><td>AAV human tau = tau class; App knock-in × humanised MAPT knock-in = combined class; risk-gene knock-ins alone are not an AD-model class</td><td>Fixed</td></tr>
"""
EN2 = [
 ("into WT rodents) with its own analysis cell</td><td>Fixed</td></tr>\n",
  "into WT rodents) with its own analysis cell</td><td>Fixed</td></tr>\n" + EN_ROWS),
 append("pre-registers analyses not yet performed, with this history.",
        " Rules D-24 to D-29 were set during Screens 2–3 of the rodent arm, after reading sample metadata, papers and file lists, but before any "
        "expression values were opened."),
 append("<td>New in 1.5 (researcher's decision)</td></tr>",
        "\n<tr><td>Frontal-cortex family, tobacco industry, tier boundaries, lane and batch confounding, model classes (D-24 to D-29)</td><td>Set "
        "after Screen 3 of the rodent arm; D-25 not adopted</td><td>New in 1.6 (researcher's decision)</td></tr>"),
]
EN = [e for e in EN if e[0] != e[1]] + EN2

FA = [
 ("<title>ND–AD Research Protocol v1.5 (FA)</title>", "<title>ND–AD Research Protocol v1.6 (FA)</title>"),
 ("نسخهٔ ۱٫۵ — متن نهایی ادغامی + miRNA + سطح‌بندی وابستگی + قواعد D-20 تا D-23، ۲۸ اکتبر ۲۰۲۶",
  "نسخهٔ ۱٫۶ — متن نهایی ادغامی + miRNA + سطح‌بندی وابستگی + قواعد D-20 تا D-29، ۲۹ اکتبر ۲۰۲۶"),
 append("جونده: تجویز پیوسته یا دست‌کم روزانه به مدت ≥۷ روز (مینی‌پمپ، آب آشامیدنی، بخار، تزریق روزانه) بدون اندازه‌گیری ترک",
        ". R-2 مرزی (با برچسب؛ D-26): تجویز روزانه به مدت ۳ تا ۶ روز، یا ≥۷ روز با برنامهٔ ۵ روز در هفته. با مواجههٔ کمتر از ۷ روز، "
        "ترکِ اندازه‌گیری‌شده سطح را از R-2 مرزی بالاتر نمی‌برد"),
 ("<td>جونده: حاد، کمتر از ۷ روز، تجویز متناوب کمتر از روزانه، یا فقط CPP</td>",
  "<td>جونده: تجویز متناوب کمتر از روزانه (جز قاعدهٔ ۵ روز در هفته در بالا)، یا فقط CPP. مواجههٔ فقط حاد (یک دوز یا چند دوز در حداکثر ۲ روز) "
  "کنار گذاشته می‌شود (D-26؛ کد حذف X14)</td>"),
 append("محدود کردن امضای نیکوتین جونده به R-1 و R-2، و امضای انسانی به H-1 در صورت وجود داده.",
        " مطالعه‌های R-2 مرزی با برچسب در امضای اصلی می‌مانند؛ حساسیتِ «مواجههٔ ≥۷ روز» (۹٫۱۴) آن‌ها را کنار می‌گذارد."),
 append("تزریق بذر تاو درون یک لاین ترانس‌ژنیک تاو جزو کلاس تاوِ همان لاین است.",
        " بیان بیش از حد تاوِ انسانی با ناقل ویروسی (AAV) جزو کلاس تاو است؛ ناک‌این App همراه با ناک‌این MAPT انسانی (تاوِ انسانیِ سالم) جزو کلاس "
        "ترکیبی است (D-29). ناک‌این ژن‌های خطر به‌تنهایی (مثل APOE4 یا Trem2-R47H) کلاس مدل AD نیستند."),
 ("کلاس‌های جدا: تکرارشونده (بیش از یک روز یا پیوسته، بدون حداقل روز)، ترک (با پروتکل قطع مستند)، خودتجویزی/مصرف داوطلبانه، CPP، و حاد (فقط اکتشافی). سن شرط ورود نیست.",
  "کلاس‌های جدا: تکرارشونده (روزانه یا پیوسته، دست‌کم ۳ روز؛ D-26)، ترک (با پروتکل قطع مستند)، خودتجویزی/مصرف داوطلبانه و CPP. مواجههٔ فقط حاد "
  "(یک دوز یا چند دوز در حداکثر ۲ روز) کنار گذاشته می‌شود (D-26). سن شرط ورود نیست."),
 append("جهت بیان، به‌خودی‌خود جهت فعالیت عملکردی یا مطلوب‌بودن تغییر را نشان نمی‌دهد.</p>",
        "\n<p>در طرح‌های تک‌سلولیِ چندگانه که هر گروه lane یا کتابخانهٔ جدا دارد، اثر گروه از اثر lane جدا نمی‌شود؛ این داده‌ها فقط در تحلیل "
        "حساسیت به کار می‌روند (D-27).</p>"),
 append("مقایسهٔ بین‌منطقه‌ای فقط اکتشافی است.",
        " استثنا (D-24): در جونده، زیرناحیه‌های پیشانی (قشر پیشانی، PFC و mPFC) به‌صورت سلول‌های جدا تحلیل می‌شوند (تحلیل اصلی)؛ افزون بر آن، "
        "یک فراتحلیل ازپیش‌ثبت‌شدهٔ «خانوادهٔ قشر پیشانی» آن‌ها را با هم ترکیب می‌کند (نوع بافت به‌عنوان تعدیل‌کننده و حذف یک بافت در هر بار) و "
        "با برچسب اکتشافی گزارش می‌شود."),
 append("مخدوش‌شدگی کامل با batch، بیماری همراه یا مداخلهٔ دیگر قابل حل فرض نمی‌شود.",
        " استثناها: D-27 (یکی‌بودن گروه و lane در طرح‌های تک‌سلولی؛ فقط حساسیت) و D-28 (دو مطالعهٔ نیکوتین جونده با احتمال مخدوش‌شدگی گروه و "
        "batch، CRA016632 و GSE59927، با برچسب BATCH نگه داشته می‌شوند)."),
 append("همهٔ موارد واردشده و مرزی به‌اضافهٔ نمونهٔ تصادفی ۲۰٪ خارج‌شده‌ها؛ اگر ممکن نبود، دامنهٔ واقعی گزارش می‌شود.",
        " وضعیت در ۲۹ اکتبر ۲۰۲۶: فعلاً بازبین دومی در دسترس نیست؛ غربال‌های ۱ تا ۳ را یک بازبین با ثبت دلیل هر تصمیم انجام داده است. اگر "
        "بازبین دوم اضافه نشود، این محدودیت گزارش می‌شود."),
 ("بودجه و تعارض منافع (از جمله صنعت دخانیات)؛",
  "بودجه و تعارض منافع (از جمله صنعت دخانیات؛ ثبت و گزارش می‌شود، بدون تحلیل حساسیت جداگانه برای کنار گذاشتن آن‌ها، D-25)؛"),
 ("در جونده مواجههٔ ≥۷ روز،", "در جونده مواجههٔ ≥۷ روز (حذف R-2 مرزی)، بدون مطالعه‌های دارای برچسب BATCH (D-27، D-28)،"),
 ("<td>بدون حداقل؛ تکرارشونده = بیش از یک روز یا پیوسته؛ کلاس‌های جدا</td><td>ثابت (از طرح قبلی)</td>",
  "<td>بدون حداقل؛ تکرارشونده = بیش از یک روز یا پیوسته؛ کلاس‌های جدا</td><td>اصلاح‌شده با D-26</td>"),
 ("<td>واردشده‌ها، مرزی‌ها و ۲۰٪ خارج‌شده‌ها</td><td>هماهنگی با استاد</td>",
  "<td>واردشده‌ها، مرزی‌ها و ۲۰٪ خارج‌شده‌ها</td><td>فعلاً در دسترس نیست (۲۹ اکتبر ۲۰۲۶)؛ در غیر این صورت محدودیت گزارش می‌شود</td>"),
 ("به جوندهٔ WT) با سلول تحلیلی جدا</td><td>ثابت</td></tr>\n",
  "به جوندهٔ WT) با سلول تحلیلی جدا</td><td>ثابت</td></tr>\n" + """<tr><td class="num">D-24</td><td>قشر پیشانی جونده</td><td>قشر پیشانی، PFC و mPFC سلول‌های جدا (تحلیل اصلی) + فراتحلیل ازپیش‌ثبت‌شدهٔ «خانوادهٔ قشر پیشانی» (اکتشافی)</td><td>ثابت</td></tr>
<tr><td class="num">D-25</td><td>صنعت دخانیات</td><td>ارتباط با صنعت دخانیات ثبت و گزارش می‌شود؛ تحلیل حساسیت جداگانه بدون این مطالعه‌ها انجام نمی‌شود</td><td>ثابت (پیشنهاد پذیرفته نشد)</td></tr>
<tr><td class="num">D-26</td><td>مرز سطح‌ها</td><td>۳ تا ۶ روز نیکوتین روزانه و برنامهٔ ۵ روز در هفته = R-2 مرزی (با برچسب)؛ مواجههٔ فقط حاد کنار گذاشته می‌شود (کد X14)</td><td>ثابت</td></tr>
<tr><td class="num">D-27</td><td>lane = گروه</td><td>طرح تک‌سلولیِ چندگانه با lane یا کتابخانهٔ جدا برای هر گروه = فقط تحلیل حساسیت</td><td>ثابت</td></tr>
<tr><td class="num">D-28</td><td>مخدوش‌شدگی batch</td><td>CRA016632 و GSE59927 با برچسب BATCH نگه داشته می‌شوند (استثنا بر ۶٫۱)؛ تحلیل حساسیت بدون مطالعه‌های دارای این برچسب</td><td>ثابت</td></tr>
<tr><td class="num">D-29</td><td>کلاس مدل</td><td>تاوِ انسانی با AAV = کلاس تاو؛ ناک‌این App × ناک‌این MAPT انسانی = کلاس ترکیبی؛ ناک‌این ژن خطر به‌تنهایی کلاس مدل AD نیست</td><td>ثابت</td></tr>
"""),
 append("ثبت آتی پیش‌ثبت تحلیل‌های انجام‌نشده با همین سابقه است.",
        " قواعد D-24 تا D-29 در غربال‌های ۲ و ۳ بازوی جونده تعیین شدند؛ یعنی پس از خواندن متادیتای نمونه‌ها، مقاله‌ها و فهرست فایل‌ها، ولی پیش از "
        "باز کردن هر مقدار بیان ژن."),
 append("<td>جدید در ۱٫۵ (تصمیم پژوهشگر)</td></tr>",
        "\n<tr><td>خانوادهٔ قشر پیشانی، صنعت دخانیات، مرز سطح‌ها، مخدوش‌شدگی lane و batch، کلاس‌های مدل (D-24 تا D-29)</td><td>پس از غربال سوم "
        "بازوی جونده افزوده شد؛ D-25 پذیرفته نشد</td><td>جدید در ۱٫۶ (تصمیم پژوهشگر)</td></tr>"),
]
FA = [e for e in FA if e[0] != e[1]]

apply("protocol_v1.5_en.html", "protocol_v1.6_en.html", EN)
apply("protocol_v1.5_fa.html", "protocol_v1.6_fa.html", FA)
print("ok")
