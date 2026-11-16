const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, BorderStyle } = require('docx');
const data = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const F = 'Tahoma';
const fa = (text, opts = {}) => new Paragraph({ bidirectional: true, alignment: AlignmentType.RIGHT, spacing: { after: opts.after ?? 120, line: 360 }, ...(opts.p || {}),
  children: [new TextRun({ text, font: F, rightToLeft: true, size: opts.size ?? 24, bold: opts.bold, color: opts.color })] });
const children = [];
children.push(new Paragraph({ heading: HeadingLevel.TITLE, bidirectional: true, alignment: AlignmentType.RIGHT,
  children: [new TextRun({ text: 'متن گفتار ارائهٔ بازوی جونده (ND × AD)', font: F, rightToLeft: true })] }));
children.push(fa('برای هر اسلاید دو بخش آمده است: «روش، برای خودت» (اصطلاح‌ها، روش‌ها، ابزارها و اسکریپت‌ها، برای جواب دادن به پرسش‌ها) و «گفتار» (آنچه در جلسه می‌گویی). عنوان هر اسلاید همان عنوان انگلیسی روی اسلاید است.', { color: '4A5366', after: 240 }));
for (const s of data) {
  children.push(new Paragraph({ heading: HeadingLevel.HEADING_1, bidirectional: true, alignment: AlignmentType.RIGHT,
    children: [new TextRun({ text: `اسلاید ${s.n}: `, font: F, rightToLeft: true }), new TextRun({ text: s.title, font: 'Arial' })] }));
  if (s.method.length) {
    children.push(new Paragraph({ heading: HeadingLevel.HEADING_2, bidirectional: true, alignment: AlignmentType.RIGHT, children: [new TextRun({ text: 'روش، برای خودت', font: F, rightToLeft: true })] }));
    for (const l of s.method) children.push(fa(l, { size: 22, color: '3A4252' }));
  }
  children.push(new Paragraph({ heading: HeadingLevel.HEADING_2, bidirectional: true, alignment: AlignmentType.RIGHT, children: [new TextRun({ text: 'گفتار', font: F, rightToLeft: true })] }));
  for (const l of s.talk) children.push(fa(l, { size: 24 }));
}
const doc = new Document({
  styles: { default: { document: { run: { font: F, size: 24 } } },
    paragraphStyles: [
      { id: 'Title', name: 'Title', basedOn: 'Normal', run: { font: F, size: 40, bold: true, color: '14213D' }, paragraph: { spacing: { before: 0, after: 200 }, keepNext: true } },
      { id: 'Heading1', name: 'Heading 1', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: F, size: 30, bold: true, color: '14213D' },
        paragraph: { spacing: { before: 360, after: 120 }, keepNext: true, outlineLevel: 0, border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: 'DDD8CC', space: 4 } } } },
      { id: 'Heading2', name: 'Heading 2', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: F, size: 24, bold: true, color: '1F6F63' },
        paragraph: { spacing: { before: 160, after: 80 }, keepNext: true, outlineLevel: 1 } }] },
  sections: [{ properties: { page: { margin: { top: 1134, bottom: 1134, left: 1134, right: 1134 } } }, children }] });
Packer.toBuffer(doc).then(b => { fs.writeFileSync(process.argv[3], b); console.log('ok'); });
