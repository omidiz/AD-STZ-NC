# one-off: Contact_Log_v19 (C-01..C-12) + 2026-10-29 updates + C-13..C-22 -> contacts/contact_log.tsv
import pandas as pd
V = pd.read_excel("inventory/ND-AD_Inventory_v1.xlsx", sheet_name="Contact_Log_v19", dtype=str).fillna("")
V = V.rename(columns={"Address as shown in Gmail": "Address(es)"})
V.insert(V.columns.get_loc("Date_reply"), "Reminder_sent", "")
V = V.set_index("Contact_ID")
REM = "2026-10-29 (user report; time not recorded)"
SRC = "; reminder: user statement in chat, 2026-10-29"
NEXT = "2026-11-05 to 2026-11-08"
for cid in ["C-03", "C-07", "C-09", "C-11", "C-12"]:
    V.loc[cid, "Reminder_sent"] = REM
    V.loc[cid, "Status"] = "Reminder sent — no reply" + (V.loc[cid, "Status"][len("Sent — no reply"):] if cid == "C-11" else "")
    V.loc[cid, "Source of record"] += SRC
    V.loc[cid, "Follow-up due"] = NEXT + (" (if no reply: LinkedIn/ResearchGate or via co-authors)" if cid == "C-11" else "")
V.loc["C-11", "Reminder_sent"] = REM + "; abbvie.com address only"
V.loc["C-04", "Reminder_sent"] = REM + "; to Prof. Xu (optional reminder)"
V.loc["C-04", "Status"] = "Reminder sent — no reply; Xue mailbox full (2026-10-22)"
V.loc["C-04", "Source of record"] += SRC
V.loc["C-04", "Follow-up due"] = NEXT + " (resend to Xue)"
V.loc["C-05", "Study (inventory ID)"] = "PMID:41236580; PRJNA1533848 (+ PRJNA1521358); PMID:42833611; PMID:42843638; PMID:39244085 (+ PRJCA018156)"
V.loc["C-05", "Reminder_sent"] = REM + "; reply-all in the thread, with 3 new studies added"
V.loc["C-05", "Status"] = "Reminder sent — no reply"
V.loc["C-05", "Questions asked"] += (" | 2026-10-29: PMID 42833611 — accession or counts + sample sheet (VTA, NAc), animals per group, aerosol control;"
                                     " PMID 42843638 — release of PRJNA1458337 or counts + sample sheet (MPTP vs MPTP + nicotine, SN);"
                                     " PMID 39244085 — is GSA PRJCA018156 its dataset, which samples are controls, how the Pre/Addicting/Post phases are defined")
V.loc["C-05", "Source of record"] += SRC
V.loc["C-05", "Follow-up due"] = NEXT
V.loc["C-06", "Study (inventory ID)"] = "PMID:40620832; PMID:40735940"
V.loc["C-06", "Recipient(s)"] += "; from 2026-10-29 cc Dr. Yingwu Mei and Dr. Qi Zhang (cerebellum study PMID 40735940)"
V.loc["C-06", "Address(es)"] += "; cc yingwumei@zzu.edu.cn, 95204601@qq.com (Europe PMC full text of PMID 40735940; PubMed 40398129)"
V.loc["C-06", "Reminder_sent"] = REM + "; reply-all in the thread with the two Cc added"
V.loc["C-06", "Status"] = "Reminder sent — no reply"
V.loc["C-06", "Questions asked"] += " | 2026-10-29: the same for the cerebellum study (PMID 40735940); whether the two studies used the same animals"
V.loc["C-06", "Source of record"] += SRC
V.loc["C-06", "Follow-up due"] = NEXT
V.loc["C-08", "Reminder_sent"] = "— (answered before the reminder round)"
V.loc["C-08", "Date_reply"] = "2026-10-23 04:22"
V.loc["C-08", "Status"] = "Answered"
V.loc["C-08", "Reply summary"] = ("Whole brain. Six samples: C1–C3 control, N1–N3 nicotine. The mixed cerebellum/striatum/brainstem marker signal (v18 read-level check) "
                                  "fits whole-brain tissue. Screen 2 (2026-10-29): PEND → ELIG, cell P:WB 3 v 3.")
V.loc["C-08", "Source of record"] += "; reply: Gmail screenshot (user, 2026-10-29)"
V.loc["C-08", "Follow-up due"] = "Closed (optional thank-you)"
V.loc["C-10", "Reminder_sent"] = "— (not sent: first author had replied); follow-up to Prof. Fryxell drafted 2026-10-29"
V.loc["C-10", "Date_reply"] = "2026-10-27 02:02 (Dr. Polesskaya, from opolesskaya@health.ucsd.edu)"
V.loc["C-10", "Status"] = "Partly answered — first author has no archive; awaiting Prof. Fryxell"
V.loc["C-10", "Reply summary"] = "Polesskaya: no archives from these experiments; she contacted Dr. Fryxell and agreed that he may share the data."
V.loc["C-10", "Source of record"] += "; reply: Gmail screenshot (user, 2026-10-29)"
V.loc["C-10", "Follow-up due"] = "Send the follow-up to Prof. Fryxell (cc Dr. Polesskaya); then " + NEXT
V = V.reset_index()
SENT = "2026-10-29 (user report; time not recorded)"
SRCN = "User statement in chat, 2026-10-29; text in contacts/Author_Emails_2026-10-29.md"
NEW = [
 ("C-13", "PMID:20633606", "Dr. David C. Perry and Dr. Norman H. Lee (George Washington University)", "dcperry48@gmail.com (PubMed 2015, personal); nhlee@gwu.edu (PubMed 2026)",
  "Per-array data, saline vs nicotine, adolescent and adult (VTA); sample sheet (group, age, RNA pool); platform and annotation; whether the 3 pools per group came from different rats"),
 ("C-14", "PMID:41533189", "Dr. Kelly J. Clemens (UNSW)", "k.clemens@unsw.edu.au (PubMed 2026)",
  "FASTQ or counts, saline vs nicotine self-administration at each time point (PL/IL mPFC); sample sheet; libraries passing QC; separate saline controls for the nicotine and cocaine experiments?"),
 ("C-15", "PMID:24021241", "Prof. Bryan Kolb (Lethbridge); cc Dr. Richelle Mychasiuk (Sydney)", "kolb@uleth.ca (PubMed 2025); cc Richelle.mychasiuk@sydney.edu.au (PubMed 2026)",
  "FASTQ or counts, saline vs nicotine (NAc, mPFC, OFC; amphetamine not needed); sample sheet; animals per group and region; raw reads archived?"),
 ("C-16", "PMID:20230807", "Dr. Mahendra Pratap Singh (CSIR-IITR, Lucknow)", "mpsingh@iitr.res.in (PubMed 2025)",
  "Per-array files, MPTP vs MPTP + nicotine and controls (striatum); sample sheet; clone annotation; animal or pool per array"),
 ("C-17", "PMID:23939186", "Prof. Henry A. Lester; cc Dr. Beverley M. Henley (Caltech)", "lester@caltech.edu (PubMed 2025); cc bhenley@caltech.edu (PubMed 2017, may be outdated)",
  "FASTQ or counts, saline vs chronic nicotine (laser-captured SNc dopaminergic neurons); sample sheet; animals or pools (2 per group); nicotine dose and duration"),
 ("C-18", "PMID:41903536", "Prof. Ying-Mei Lu and Prof. Feng Han (Nanjing Medical University); cc Dr. Eugene Yujun Xu (University of Chicago)",
  "lufx@njmu.edu.cn, fenghan169@njmu.edu.cn; cc yxu@bsd.uchicago.edu (PubMed 2026, all three corresponding)",
  "Accession, or reads/counts, control vs nicotine withdrawal (MHb cholinergic neurons); sample sheet; one animal per library?; time from end of exposure to collection"),
 ("C-19", "PMID:42526368", "Prof. Zhigang Lu; cc Dr. Qian Wang (Nanjing University of Chinese Medicine)", "luzg@njucm.edu.cn; cc aqqwang@126.com (PubMed 2026)",
  "FASTQ or counts, control vs nicotine CPP without M511 (VTA); sample sheet; assay type, animals per group, CPP schedule"),
 ("C-20", "PMID:15890456", "Prof. Natale Belluardo (Palermo); cc Prof. Kjell Fuxe (Karolinska Institutet)", "natale.belluardo@unipa.it (PubMed 2018); cc kjell.fuxe@ki.se (PubMed 2026)",
  "CEL files (RG-U34A) or per-sample matrix, nicotine vs control (cortex); sample sheet; saline controls on the same schedule?; arrays and animals per group"),
 ("C-21", "PMID:16258852; PMID:17268848", "Dr. Csaba Vadasz and Dr. Mariko Saito (Nathan S. Kline Institute)", "vadasz@nki.rfmh.org (PubMed 2020); mariko.saito@nki.rfmh.org (PubMed 2023)",
  "Per-array data, saline / nicotine / withdrawal per strain; sample sheet; platform and annotation; animal or pool per array"),
 ("C-22", "CNP0006850 (PMID:41051385)", "Prof. Jidong Cheng and Prof. Xin Wang (Xiamen University)", "jdcheng@xah.xmu.edu.cn, wangx@xmu.edu.cn (Europe PMC full text)",
  "Whether CNP0006850 holds the paper's data and when samples are released; sample sheet (AD vs WT; uric acid vs control; sex, age, animal ID); AD line, tissue or cells, WT group sequenced?"),
]
rows = [dict(zip(V.columns, [cid, st, rc, ad, SENT, "", "", "Sent — no reply", q, "", SRCN, NEXT])) for cid, st, rc, ad, q in NEW]
out = pd.concat([V, pd.DataFrame(rows)], ignore_index=True)
out.to_csv("contacts/contact_log.tsv", sep="\t", index=False)
print(out[["Contact_ID", "Status", "Reminder_sent"]].to_string(index=False))
