# Portfolio wording

## عنوان فارسی

ساخت پایگاه دادهٔ سفارشی برای حاشیه‌نویسی واریانت‌های NGS

## متن معرفی فارسی

در این پروژه، یک گردش‌کار پایتونی برای اتصال شواهد پایگاه CIViC به
نگاشت‌های ژنومی Ensembl VEP و آماده‌سازی دیتابیس SNV برای ANNOVAR
توسعه دادم. تمرکز پروژه بر تبدیل فرمت‌ها، حفظ ارتباط دقیق واریانت با
شواهد بیماری، کنترل مرجع ژنوم و ثبت منشأ داده‌ها بود.

در نسخهٔ بازآرایی‌شده، رابط خط فرمان، گزارش موارد حذف‌شده و ۱۸ تست
خودکار اضافه شد. بازپردازش خروجی تاریخی GRCh38، از روی یک جدول
۴٬۵۱۱ ردیفی شواهد، به ۴۲۷ واریانت SNV ژنومی و ۹۹۳ شناسهٔ شاهد
رسید. این اعداد شمارش داده‌های حفظ‌شده‌اند؛ اعتبارسنجی بالینی یا
معیار دقت مدل محسوب نمی‌شوند.

## English title

CIViC-to-VEP Integration for a Custom SNV Annotation Database

## English description

Developed a Python workflow to integrate CIViC molecular-profile evidence with
Ensembl VEP mappings and export an ANNOVAR-compatible SNV membership database.
The refactored version preserves variant-specific evidence and matching
transcripts, enforces genome-assembly consistency, records input provenance and
reports unsupported or ambiguous records. Validated with 18 automated tests.

Local reprocessing of a historical 4,511-row evidence snapshot retained 427
genomic SNVs linked to 993 evidence IDs from the supplied GRCh38 VEP output.
These are retained-record counts, not measures of clinical validity or accuracy.

## Short CV entry

Built a Python CIViC/VEP integration workflow for custom SNV annotation database
preparation, with profile-specific evidence joins, genome-build validation,
provenance tracking and 18 automated tests.

## Skills demonstrated

Python; bioinformatics data integration; CIViC; VEP; ANNOVAR database formats;
VCF/TSV parsing; HGVS-style protein descriptions; genome-build quality checks;
automated testing; reproducible command-line workflows.

## Scope and chronology

The original project dates to 2025. CLI refactoring, QA, tests and this
documentation were added in December 2026. Describe the repository as a
knowledgebase preparation tool or variant annotation component. Claims of a
complete NGS pipeline, patient diagnosis, therapeutic recommendation, validated
protein-to-genome mapping or clinical deployment are not supported by this work.
