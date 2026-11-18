# بخش نیکوتین، مرحلهٔ پردازش: دستور اجرا در Kaggle

سه دور اجرا داریم. همهٔ نوت‌بوک‌ها:
- **Accelerator: None** (فقط CPU؛ هر نوت‌بوک ۴ هسته)
- **Internet: On**
- **Secrets:** همان `GITHUB_TOKEN` قبلی فعال باشد (Add-ons → Secrets).
- اجرا با **Save Version → Save & Run All (Commit)** تا خروجی بماند.

## سلول ۱ (در همهٔ نوت‌بوک‌ها یکسان)

```python
import os, subprocess
from kaggle_secrets import UserSecretsClient
tok = UserSecretsClient().get_secret("GITHUB_TOKEN")
os.makedirs("/kaggle/temp", exist_ok=True)
subprocess.run(f"git clone -q --depth 1 -b New https://x-access-token:{tok}@github.com/omidiz/AD-STZ-NC.git /kaggle/temp/AD-STZ-NC",
               shell=True, check=True)
subprocess.run('git -C /kaggle/temp/AD-STZ-NC config user.name "ndad-kaggle" && '
               'git -C /kaggle/temp/AD-STZ-NC config user.email "ndad-kaggle@users.noreply.github.com"', shell=True, check=True)
print("repository ready (branch New)")
```

## دور ۱: ساختن دو فهرست ژنوم (۲ نوت‌بوک، هم‌زمان؛ حدود ۱ تا ۳ ساعت)

| نوت‌بوک | سلول ۲ |
|---|---|
| `nic-index-star` | `!ROLE=index_star bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh` |
| `nic-index-salmon` | `!ROLE=index_salmon bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh` |

## دور ۲: شمارش ۱۲۸ نمونه (۱۹ نوت‌بوک، هم‌زمان؛ حدود ۸ تا ۱۱ ساعت)

بعد از تمام شدن دور ۱. در هر نوت‌بوک، پیش از اجرا: **Add Input → Your Work → خروجی `nic-index-star` و `nic-index-salmon`** (هر دو).

| نوت‌بوک | سلول ۲ |
|---|---|
| `nic-q-0` | `!ROLE=quant SHARD=0 bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh` |
| `nic-q-1` | `!ROLE=quant SHARD=1 bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh` |
| ... | ... |
| `nic-q-18` | `!ROLE=quant SHARD=18 bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh` |

هر نمونهٔ تمام‌شده همان لحظه در GitHub ذخیره می‌شود. اگر نوت‌بوکی به سقف ۱۲ ساعت رسید، همان نوت‌بوک را دوباره اجرا کنید: نمونه‌های تمام‌شده را رد می‌کند و از ادامه شروع می‌کند.

## دور ۳: جدول‌های شمارش و گزارش کیفیت (۱ نوت‌بوک؛ حدود ۱ ساعت)

بعد از تمام شدن همهٔ ۱۹ نوت‌بوک.

| نوت‌بوک | سلول ۲ |
|---|---|
| `nic-qc` | `!ROLE=qc bash /kaggle/temp/AD-STZ-NC/New_start/03_nicotine/kaggle/run.sh` |

خروجی در `New_start/03_nicotine/results/` (counts و qc) ذخیره می‌شود. بعد از آن کار متوقف می‌شود تا نمونه‌ها بررسی شوند؛ مرحلهٔ DEG پس از تأیید.
