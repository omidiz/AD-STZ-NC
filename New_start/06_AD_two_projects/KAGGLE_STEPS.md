# مرحلهٔ ۶: شمارش در Kaggle

**شمارش:** ۸۰ نمونه در ۱۲۸ run، حدود ۵۷۳ گیگ. ۲۴ بخش (shard)، هر کدام حدود ۲۴ گیگ و حدود ۹ تا ۱۰ ساعت.
- PRJNA707410: همهٔ ۴۸ نمونه (هر نمونه ۲ run).
- PRJNA1301423: ۳۲ نمونه (APP/PS1 و WT در Batch2 و Batch1).

خط لوله همان مراحل قبل است: fastp → salmon و STAR → featureCounts.

## تنظیمات همهٔ نوت‌بوک‌ها
- **Accelerator:** None (فقط CPU، ۴ هسته)
- **Internet:** On
- **Secrets:** `GITHUB_TOKEN_AD` فعال باشد (Add-ons → Secrets).
- **Input:** از Add Input خروجی دو نوت‌بوک فهرست ژنوم (`nic-index-star` و `nic-index-salmon`) را اضافه کنید، مثل دفعهٔ قبل.
- **اجرا:** با Save Version → Save & Run All (Commit).

## سلول ۱ (در همهٔ نوت‌بوک‌ها یکسان)

```python
import os, subprocess
from kaggle_secrets import UserSecretsClient
tok = UserSecretsClient().get_secret("GITHUB_TOKEN_AD")
os.makedirs("/kaggle/temp", exist_ok=True)
subprocess.run(f"git clone -q --depth 1 -b New https://x-access-token:{tok}@github.com/omidiz/AD-STZ-NC.git /kaggle/temp/AD-STZ-NC",
               shell=True, check=True)
subprocess.run('git -C /kaggle/temp/AD-STZ-NC config user.name "ndad-kaggle" && '
               'git -C /kaggle/temp/AD-STZ-NC config user.email "ndad-kaggle@users.noreply.github.com"', shell=True, check=True)
print("repository ready (branch New)")
```

## سلول ۲ (فقط عدد SHARD عوض می‌شود)

```
!ROLE=quant SHARD=0 RUNS=New_start/06_AD_two_projects/runs_new.tsv bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh
```

- **دور اول:** ۲۰ نوت‌بوک با SHARD=0 تا 19.
- **دور دوم:** بعد از تمام شدن هر کدام، ۴ نوت‌بوک با SHARD=20 تا 23.

هر run تمام‌شده همان لحظه در GitHub ذخیره می‌شود. اگر نوت‌بوکی به سقف زمان رسید، همان را دوباره اجرا کنید؛ از جایی که مانده بود ادامه می‌دهد.

لاگ هر بخش در `New_start/03_nicotine/results/logs/quant_ad6_<shard>.log` ذخیره می‌شود.
