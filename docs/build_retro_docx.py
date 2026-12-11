# -*- coding: utf-8 -*-
"""Build the Word version of the R package retrospective guide."""

from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING, WD_BREAK
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.section import WD_SECTION
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

OUT = r"E:\R包开发\polycdcat\docs\R包开发复盘指导语.docx"

DARK = RGBColor(0x1F, 0x3B, 0x57)
ACCENT = RGBColor(0x1A, 0x6E, 0x8B)
GREY = RGBColor(0x59, 0x59, 0x59)

CODE_FONT = "Consolas"
BODY_EA = "微软雅黑"
HEAD_EA = "微软雅黑"


# ---------------------------------------------------------------- helpers
def set_run_fonts(run, ascii_font="Calibri", ea_font=BODY_EA, size=None,
                  bold=None, color=None):
    run.font.name = ascii_font
    rpr = run._element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    rfonts.set(qn("w:ascii"), ascii_font)
    rfonts.set(qn("w:hAnsi"), ascii_font)
    rfonts.set(qn("w:eastAsia"), ea_font)
    if size is not None:
        run.font.size = Pt(size)
    if bold is not None:
        run.font.bold = bold
    if color is not None:
        run.font.color.rgb = color


def shade(cell, hex_fill):
    tcpr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), hex_fill)
    tcpr.append(shd)


def cell_margins(cell, top=60, bottom=60, left=100, right=100):
    tcpr = cell._tc.get_or_add_tcPr()
    mar = OxmlElement("w:tcMar")
    for tag, val in (("top", top), ("bottom", bottom),
                     ("start", left), ("end", right)):
        el = OxmlElement(f"w:{tag}")
        el.set(qn("w:w"), str(val))
        el.set(qn("w:type"), "dxa")
        mar.append(el)
    tcpr.append(mar)


def body(text, size=10.5, bold=False, color=None, space_after=6,
         align=None, first_indent=None, italic=False):
    par = doc.add_paragraph()
    pf = par.paragraph_format
    pf.space_before = Pt(0)
    pf.space_after = Pt(space_after)
    pf.line_spacing_rule = WD_LINE_SPACING.MULTIPLE
    pf.line_spacing = 1.45
    if first_indent is not None:
        pf.first_line_indent = Cm(first_indent)
    if align is not None:
        par.alignment = align
    run = par.add_run(text)
    run.italic = italic
    set_run_fonts(run, "Calibri", BODY_EA, size, bold, color)
    return par


def rich(parts, size=10.5, space_after=6, indent=None):
    """parts: list of (text, bold, mono)."""
    par = doc.add_paragraph()
    pf = par.paragraph_format
    pf.space_before = Pt(0)
    pf.space_after = Pt(space_after)
    pf.line_spacing_rule = WD_LINE_SPACING.MULTIPLE
    pf.line_spacing = 1.45
    if indent is not None:
        pf.left_indent = Cm(indent)
    for text, bold, mono in parts:
        run = par.add_run(text)
        if mono:
            set_run_fonts(run, CODE_FONT, CODE_FONT, size - 1, bold, ACCENT)
        else:
            set_run_fonts(run, "Calibri", BODY_EA, size, bold, None)
    return par


def h1(number, text):
    doc.add_page_break()
    par = doc.add_paragraph(style="Heading 1")
    pf = par.paragraph_format
    pf.space_before = Pt(0)
    pf.space_after = Pt(4)
    pf.keep_with_next = True
    run = par.add_run(f"{number}")
    set_run_fonts(run, "Calibri", HEAD_EA, 22, True, ACCENT)
    run2 = par.add_run("  " + text)
    set_run_fonts(run2, "Calibri", HEAD_EA, 18, True, DARK)

    line = doc.add_paragraph()
    line.paragraph_format.space_before = Pt(0)
    line.paragraph_format.space_after = Pt(10)
    ppr = line._p.get_or_add_pPr()
    pbdr = OxmlElement("w:pBdr")
    bottom = OxmlElement("w:bottom")
    bottom.set(qn("w:val"), "single")
    bottom.set(qn("w:sz"), "12")
    bottom.set(qn("w:space"), "1")
    bottom.set(qn("w:color"), "1A6E8B")
    pbdr.append(bottom)
    ppr.append(pbdr)


def h2(text):
    par = doc.add_paragraph(style="Heading 2")
    pf = par.paragraph_format
    pf.space_before = Pt(13)
    pf.space_after = Pt(5)
    pf.keep_with_next = True
    run = par.add_run(text)
    set_run_fonts(run, "Calibri", HEAD_EA, 13, True, DARK)


def h3(text):
    par = doc.add_paragraph(style="Heading 3")
    pf = par.paragraph_format
    pf.space_before = Pt(9)
    pf.space_after = Pt(3)
    pf.keep_with_next = True
    run = par.add_run(text)
    set_run_fonts(run, "Calibri", HEAD_EA, 11, True, ACCENT)


def bullet(text, bold_head=None, level=0):
    par = doc.add_paragraph()
    pf = par.paragraph_format
    pf.space_before = Pt(0)
    pf.space_after = Pt(3)
    pf.line_spacing_rule = WD_LINE_SPACING.MULTIPLE
    pf.line_spacing = 1.4
    pf.left_indent = Cm(0.75 + 0.6 * level)
    pf.first_line_indent = Cm(-0.45)
    run = par.add_run("• " if level == 0 else "– ")
    set_run_fonts(run, "Calibri", BODY_EA, 10.5, False, ACCENT)
    if bold_head:
        r1 = par.add_run(bold_head)
        set_run_fonts(r1, "Calibri", BODY_EA, 10.5, True, None)
    r2 = par.add_run(text)
    set_run_fonts(r2, "Calibri", BODY_EA, 10.5, False, None)
    return par


def table(headers, rows, widths=None, font=9.5, header_fill="1A6E8B",
          zebra=True):
    tbl = doc.add_table(rows=1, cols=len(headers))
    tbl.style = "Table Grid"
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False

    # fixed layout so the explicit widths below are honoured by Word
    tblpr = tbl._tbl.tblPr
    layout = OxmlElement("w:tblLayout")
    layout.set(qn("w:type"), "fixed")
    tblpr.append(layout)

    # repeat the header row when the table breaks across pages
    trpr = tbl.rows[0]._tr.get_or_add_trPr()
    hdr_flag = OxmlElement("w:tblHeader")
    hdr_flag.set(qn("w:val"), "true")
    trpr.append(hdr_flag)

    hdr = tbl.rows[0].cells
    for i, text in enumerate(headers):
        hdr[i].text = ""
        par = hdr[i].paragraphs[0]
        par.alignment = WD_ALIGN_PARAGRAPH.CENTER
        par.paragraph_format.space_before = Pt(0)
        par.paragraph_format.space_after = Pt(0)
        run = par.add_run(text)
        set_run_fonts(run, "Calibri", BODY_EA, font + 0.5, True,
                      RGBColor(0xFF, 0xFF, 0xFF))
        shade(hdr[i], header_fill)
        cell_margins(hdr[i])

    for r_idx, row in enumerate(rows):
        cells = tbl.add_row().cells
        for c_idx, text in enumerate(row):
            cells[c_idx].text = ""
            par = cells[c_idx].paragraphs[0]
            par.paragraph_format.space_before = Pt(0)
            par.paragraph_format.space_after = Pt(0)
            par.paragraph_format.line_spacing = 1.15
            mono = text.startswith("`") and text.endswith("`")
            label = str(text).strip("`") if mono else str(text)
            run = par.add_run(label)
            if mono:
                set_run_fonts(run, CODE_FONT, CODE_FONT, font - 0.5, False, ACCENT)
            else:
                set_run_fonts(run, "Calibri", BODY_EA, font, False, None)
            cell_margins(cells[c_idx])
            if zebra and r_idx % 2 == 1:
                shade(cells[c_idx], "F2F6F8")

    if widths:
        tblw = OxmlElement("w:tblW")
        tblw.set(qn("w:w"), str(int(sum(widths) * 567)))
        tblw.set(qn("w:type"), "dxa")
        tblpr.append(tblw)
        for i, w in enumerate(widths):
            tbl.columns[i].width = Cm(w)
        for row in tbl.rows:
            for i, w in enumerate(widths):
                row.cells[i].width = Cm(w)

    spacer(4)
    return tbl


def code(lines, size=9):
    tbl = doc.add_table(rows=1, cols=1)
    tbl.style = "Table Grid"
    tbl.autofit = False
    tblpr = tbl._tbl.tblPr
    layout = OxmlElement("w:tblLayout")
    layout.set(qn("w:type"), "fixed")
    tblpr.append(layout)
    cell = tbl.rows[0].cells[0]
    cell.width = Cm(16.4)
    tbl.columns[0].width = Cm(16.4)
    # keep a code block on one page instead of splitting it
    trpr = tbl.rows[0]._tr.get_or_add_trPr()
    cant = OxmlElement("w:cantSplit")
    cant.set(qn("w:val"), "true")
    trpr.append(cant)
    shade(cell, "F4F6F7")
    cell_margins(cell, 80, 80, 140, 100)
    cell.text = ""
    first = True
    for line in lines:
        par = cell.paragraphs[0] if first else cell.add_paragraph()
        first = False
        par.paragraph_format.space_before = Pt(0)
        par.paragraph_format.space_after = Pt(0)
        par.paragraph_format.line_spacing = 1.05
        run = par.add_run(line)
        set_run_fonts(run, CODE_FONT, CODE_FONT, size, False, RGBColor(0x20, 0x20, 0x20))
    spacer(6)
    return tbl


def gate(text):
    tbl = doc.add_table(rows=1, cols=1)
    tbl.style = "Table Grid"
    tbl.autofit = False
    tblpr = tbl._tbl.tblPr
    layout = OxmlElement("w:tblLayout")
    layout.set(qn("w:type"), "fixed")
    tblpr.append(layout)
    cell = tbl.rows[0].cells[0]
    cell.width = Cm(16.4)
    tbl.columns[0].width = Cm(16.4)
    shade(cell, "E8F3EE")
    cell_margins(cell, 70, 70, 140, 100)
    par = cell.paragraphs[0]
    par.paragraph_format.space_before = Pt(0)
    par.paragraph_format.space_after = Pt(0)
    r1 = par.add_run("闸门  ")
    set_run_fonts(r1, "Calibri", BODY_EA, 10, True, RGBColor(0x1E, 0x6B, 0x45))
    r2 = par.add_run(text)
    set_run_fonts(r2, "Calibri", BODY_EA, 10, False, None)
    spacer(8)
    return tbl


def spacer(pts=6):
    par = doc.add_paragraph()
    par.paragraph_format.space_before = Pt(0)
    par.paragraph_format.space_after = Pt(0)
    par.paragraph_format.line_spacing = Pt(pts)
    return par


def add_page_field(par):
    run = par.add_run()
    fld_begin = OxmlElement("w:fldChar")
    fld_begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = " PAGE "
    fld_sep = OxmlElement("w:fldChar")
    fld_sep.set(qn("w:fldCharType"), "separate")
    txt = OxmlElement("w:t")
    txt.text = "1"
    fld_end = OxmlElement("w:fldChar")
    fld_end.set(qn("w:fldCharType"), "end")
    run._r.append(fld_begin)
    run._r.append(instr)
    run._r.append(fld_sep)
    run._r.append(txt)
    run._r.append(fld_end)
    set_run_fonts(run, "Calibri", BODY_EA, 9, False, GREY)


# ---------------------------------------------------------------- document
doc = Document()

sec = doc.sections[0]
sec.page_width = Cm(21.0)
sec.page_height = Cm(29.7)
sec.left_margin = Cm(2.3)
sec.right_margin = Cm(2.3)
sec.top_margin = Cm(2.2)
sec.bottom_margin = Cm(2.0)

normal = doc.styles["Normal"]
normal.font.name = "Calibri"
normal.font.size = Pt(10.5)
normal.element.rPr.rFonts.set(qn("w:eastAsia"), BODY_EA)
normal.paragraph_format.line_spacing = 1.45

# footer with page number
footer = sec.footer
fp = footer.paragraphs[0]
fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = fp.add_run("R 包开发复盘指导语  ·  polycdcat 0.5.0  ·  ")
set_run_fonts(r, "Calibri", BODY_EA, 9, False, GREY)
add_page_field(fp)

# ---------------------------------------------------------------- cover
spacer(60)
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.LEFT
p.paragraph_format.space_after = Pt(2)
run = p.add_run("复盘指导语")
set_run_fonts(run, "Calibri", HEAD_EA, 34, True, DARK)

p = doc.add_paragraph()
p.paragraph_format.space_after = Pt(18)
run = p.add_run("R 包从零开发到 CRAN 上架")
set_run_fonts(run, "Calibri", HEAD_EA, 20, False, ACCENT)

line = doc.add_paragraph()
line.paragraph_format.space_before = Pt(0)
line.paragraph_format.space_after = Pt(22)
ppr = line._p.get_or_add_pPr()
pbdr = OxmlElement("w:pBdr")
bottom = OxmlElement("w:bottom")
bottom.set(qn("w:val"), "single")
bottom.set(qn("w:sz"), "18")
bottom.set(qn("w:space"), "1")
bottom.set(qn("w:color"), "1A6E8B")
pbdr.append(bottom)
ppr.append(pbdr)

body("以 polycdcat 0.5.0 为实例，总结十条核心经验，形成可复制的十阶段工作流、"
     "质量闸门清单与反模式清单，供下一个 R 包直接套用。",
     size=11.5, color=GREY, space_after=30)

for label, value in [
    ("对象", "polycdcat 0.5.0（折衷/多级评分 CD-CAT 工具包）"),
    ("范围", "命名与骨架、模块化编码、文档、测试、手册、英文化、CI、CRAN 提交"),
    ("结论", "技术上已达标，剩余为证据收集与提交材料"),
]:
    par = doc.add_paragraph()
    par.paragraph_format.space_after = Pt(6)
    r1 = par.add_run(f"{label}　")
    set_run_fonts(r1, "Calibri", BODY_EA, 10.5, True, DARK)
    r2 = par.add_run(value)
    set_run_fonts(r2, "Calibri", BODY_EA, 10.5, False, None)

spacer(40)
body("2026 年 12 月", size=10.5, color=GREY)

# ---------------------------------------------------------------- toc
doc.add_page_break()
p = doc.add_paragraph()
p.paragraph_format.space_after = Pt(12)
run = p.add_run("目　录")
set_run_fonts(run, "Calibri", HEAD_EA, 18, True, DARK)

toc_items = [
    ("1", "复盘定位：这次到底做了什么"),
    ("2", "十条核心经验"),
    ("3", "可复制工作流（十阶段 + 闸门）"),
    ("4", "模板：.Rbuildignore 与 .gitignore"),
    ("5", "质量闸门总表"),
    ("6", "反模式清单"),
    ("7", "时间与人力分配"),
    ("8", "可并行加速的环节"),
    ("9", "下次开工的一页清单"),
    ("10", "总结"),
]
for num, title in toc_items:
    par = doc.add_paragraph()
    par.paragraph_format.space_after = Pt(7)
    par.paragraph_format.left_indent = Cm(0.4)
    r1 = par.add_run(f"{num}　")
    set_run_fonts(r1, "Calibri", HEAD_EA, 11, True, ACCENT)
    r2 = par.add_run(title)
    set_run_fonts(r2, "Calibri", HEAD_EA, 11, False, DARK)

spacer(16)
body("说明：本文所有数字与案例均来自 polycdcat 0.5.0 的真实开发过程，"
     "包括遇到的失败与返工。", size=9.5, color=GREY)

# ================================================================ 1
h1("1", "复盘定位：这次到底做了什么")
body("从“一个能跑的脚本集合”到“一个能提交 CRAN 的包”，实际经历了八个阶段：")
code(["命名与骨架 → 模块化编码 → 文档 → 测试 → 手册 → 英文化 → CI → 提交"])
body("这个顺序不是设计出来的，而是被问题推着走出来的：先写代码，发现文档缺失；"
     "补文档，发现中文过不了 Rd；改英文，发现手册生成失败；"
     "上 CI，发现平台差异；准备提交，发现提交材料里的数字过期。"
     "把这条路径固化下来，就是本文第三节的工作流。")

h2("1.1 关键指标")
table(
    ["指标", "结果"],
    [
        ["导出函数", "114 个（4 个模块）"],
        ["Rd 文档", "133 个，18 978 行 roxygen"],
        ["测试断言", "2 588 条 / 46 个测试文件"],
        ["vignette", "4 个"],
        ["源码非 ASCII", "0（R/、man/、vignettes/、inst/）"],
        ["代码注释率", "20% → 40%"],
        ["R CMD check", "0 ERROR / 0 WARNING / 0 NOTE"],
        ["CI", "4 平台全绿（含 R-devel、oldrel-1）"],
        ["源码包", "924 KB，提交 CRAN"],
    ],
    widths=[4.5, 11.9],
)

h2("1.2 一句话结论")
body("R 包上 CRAN 的本质不是“写代码”，而是“让机器在别人的机器上验证你的代码”。"
     "所以真正的工作量在：约定、模板、文档、验证、材料。")

# ================================================================ 2
h1("2", "十条核心经验")
body("以下十条都来自实际返工，按“现象 → 教训 → 做法”组织。")

experiences = [
    ("2.1　命名先查重，改名的代价是全局的",
     [("现象", "本项目原名 cdcat，与 CRAN 已有包冲突，被迫改名 polycdcat；"
              "目录、DESCRIPTION、手册、README、脚本、Git 仓库全部要改一遍。"),
      ("教训", "命名是唯一“返工成本覆盖全项目”的决策。"),
      ("做法", "立项第一件事就查 cran.r-project.org/package=<name>，再搜 GitHub。"
              "宁可多加前缀（poly-、cd-），也不要撞名后返工。")]),
    ("2.2　.Rbuildignore 要在第一天就写",
     [("现象", "后期 .github/、docs/、scripts/、生成的手册、.Rcheck 目录逐个混进 tarball，"
              "每次都触发 NOTE 或 WARNING，来回补规则。"),
      ("教训", "打包含义是“白名单之外全部排除”，不是“记得排除”。"),
      ("做法", "建包时写好完整清单（见第四节模板），新增任何目录立刻加规则。")]),
    ("2.3　模块隔离必须用脚本强制，不能靠自觉",
     [("现象", "四个模块约定互不调用，但文档里的 @seealso 链接、示例代码、测试文件"
              "都会不经意越界，人工检查根本看不住。"),
      ("教训", "凡是“约定”，都要有机器执行者。"),
      ("做法", "写 tools/check-modules.R，扫描代码行与 roxygen 行，发现跨模块引用就退出 1，"
              "并挂进测试套件。")]),
    ("2.4　roxygen 只生成、绝不手改",
     [("现象", "手改 man/*.Rd 后，下一次 roxygenise() 丢失修改；"
              "还出现过 \\describe{} 被破坏、Rd2ex 报 Rd 解析错误。"),
      ("教训", "生成物不能成为事实来源。"),
      ("做法", "改文档 = 改 #' 注释；然后 roxygen2::roxygenise(\".\")；"
              "再检查 man/ 的 diff。")]),
    ("2.5　纯 ASCII 是最省事的一个决定",
     [("现象", "中文写在 R/ 里导致：Rd 生成异常、Rd2pdf 失败、CRAN 拼写检查报错、"
              "跨平台编码问题；整套英文化耗时数小时。"),
      ("教训", "编码问题不会自己消失，只会在最后一天爆发。"),
      ("做法", "源码与文档只用 ASCII，数学符号写成文字（eta、alpha、sum）；"
              "中文说明放 docs/*.md 与 README.zh.md 并全部进 .Rbuildignore；"
              "DESCRIPTION 加 Language: en-US，术语用 inst/WORDLIST 兜底。")]),
    ("2.6　示例既要能跑，也要跑得快",
     [("现象", "R CMD check 会跑示例；CRAN 现在连 \\donttest{} 也跑。"
              "慢示例会让检查超时。"),
      ("教训", "示例是给审稿人和用户看的，不是压力测试。"),
      ("做法", "快示例控制在 5 秒内；慢示例放 \\donttest{} 但总时长可控；"
              "依赖 Suggests 的示例用 @examplesIf requireNamespace(...)；"
              "依赖 Suggests 的 vignette 代码块用 eval = requireNamespace(...)。")]),
    ("2.7　三个平台差异会让你怀疑人生",
     [("现象", "R CMD Rd2pdf 遇到非 ASCII 路径（如 E:\\R包开发\\）直接崩溃；"
              "Windows 没有 zip 命令，--build 打包步骤警告；"
              "R-devel 在 Linux 上没有预编译包，依赖全从源码编译，40 分钟正常。"),
      ("教训", "跨平台问题的解法通常是“绕开”，不是“修好”。"),
      ("做法", "生成手册前把包复制到纯 ASCII 临时目录；"
              "手写 zip 用 .NET ZipArchive 且条目名用正斜杠；"
              "别对 R-devel 的耗时感到意外。")]),
    ("2.8　离线环境只能做“半个”检查",
     [("现象", "R CMD check --as-cran 需要访问 CRAN 做 incoming feasibility，"
              "断网时直接 Error in read.dcf(con)。"),
      ("教训", "本地绿灯不等于 CRAN 绿灯。"),
      ("做法", "本地离线用普通 check（并设 _R_CHECK_CRAN_INCOMING_=false）；"
              "联网后再跑真 --as-cran，或用 win-builder。")]),
    ("2.9　GitHub Actions 的三个坑",
     [("现象", "一、concurrency: cancel-in-progress: true 会在推文档时取消已跑完三个平台的运行；"
              "二、免费账户的 macOS runner 排队 15 分钟自动 cancelled，一个步骤都没跑，"
              "整个运行永远 queued；三、没有超时保护的任务会挂几小时。"),
      ("教训", "CI 配置的错误会让“有结果”变成“永远没结果”。"),
      ("做法", "去掉 cancel-in-progress 或直接删 concurrency；"
              "从矩阵删掉 macOS（CRAN 自己会跑）；加 timeout-minutes。")]),
    ("2.10　提交材料的数字会过期",
     [("现象", "cran-comments.md 写“2 551 条断言”，加了 37 条测试后就对不上；"
              "而且同一份文件里出现两次这个数字，漏改一处就会被看到。"),
      ("教训", "文档里的数字是负债，需要有核对手段。"),
      ("做法", "提交前写脚本把文件里所有数字与实际值核对一遍"
              "（导出数、Rd 数、vignette 数、断言数、测试文件数）。")]),
]

for title, items in experiences:
    h2(title)
    for label, text in items:
        par = doc.add_paragraph()
        pf = par.paragraph_format
        pf.space_before = Pt(0)
        pf.space_after = Pt(4)
        pf.left_indent = Cm(1.5)
        pf.first_line_indent = Cm(-1.5)
        pf.line_spacing = 1.4
        r1 = par.add_run(f"{label}　")
        set_run_fonts(r1, "Calibri", BODY_EA, 10.5, True, ACCENT)
        r2 = par.add_run(text)
        set_run_fonts(r2, "Calibri", BODY_EA, 10.5, False, None)

# ================================================================ 3
h1("3", "可复制工作流（十阶段 + 闸门）")
body("每个阶段都有闸门：不通过不进下一阶段。阶段 0 到阶段 9 是“从零到上架”，"
     "阶段 10 是长期维护。")

stages = [
    ("3.1　阶段 0：立项与骨架（约半天）",
     [["查重命名", "CRAN + GitHub 搜名字"],
      ["建目录", "R/ man/ tests/testthat/ vignettes/ inst/ tools/"],
      ["写 DESCRIPTION", "Package / Title / Version 0.0.1 / Authors@R / Description / License / Encoding / Language"],
      ["写忽略文件", ".Rbuildignore、.gitignore（见第四节）"],
      ["git init", "越早越好，第一次提交就包含骨架"]],
     [4.0, 12.4],
     "R CMD build 成功；空包 R CMD check 通过。"),
    ("3.2　阶段 1：模块化编码（约占一半工作量）",
     [["定模块前缀", "如 p01_ / n01_ / ppoly_ / npoly_，一个前缀一个模块"],
      ["写隔离检查脚本", "tools/check-modules.R，扫描代码与 roxygen 行"],
      ["公共层放 00-common.R", "工具函数、统一错误构造 .cdcat_abort()"],
      ["模块内分文件", "bank / select / run / indices / curve，便于文档与测试对应"]],
     [4.0, 12.4],
     "隔离检查通过；每个模块单独可跑通一个最小例子。"),
    ("3.3　阶段 2：文档（与代码同步写）",
     [["每个参数问 9 个问题", "类型、长度、取值、缺失值、与其他参数关系、传错的后果、默认值理由、对结果的影响、何时该改"],
      ["@return", "用 \\describe{} 逐项说明，矩阵要写清行列名"],
      ["@examples", "三段式：正例 → 变体 → 边界与报错（用 tryCatch 打印错误原文）"],
      ["@family 与 @seealso", "同模块串联；跨模块引用会触发隔离检查"]],
     [4.0, 12.4],
     "roxygenise() 无警告；每个导出函数的示例都能独立跑通。"),
    ("3.4　阶段 3：测试",
     [["正常路径", "主流程与各参数组合"],
      ["边界", "K=1、J=K、空输入、单元素"],
      ["错误路径", "断言错误消息原文，而不是只断言“会报错”"],
      ["模块隔离", "把检查脚本挂进测试"],
      ["随机性", "固定 seed，断言可复现"]],
     [4.0, 12.4],
     "0 failure / 0 error，断言总数记录在案。"),
    ("3.5　阶段 4：手册与 vignette",
     [["PDF 手册", "复制到纯 ASCII 目录后 R CMD Rd2pdf --no-preview --no-index"],
      ["HTML 手册", "循环 tools::Rd2HTML 拼接"],
      ["vignette", "每个模块一个：是什么 → 怎么用 → 参数表 → 参考文献"]],
     [4.0, 12.4],
     "PDF 无 LaTeX 错误；页数与主题数记录；HTML 主题数等于 Rd 数。"),
    ("3.6　阶段 5：英文化与拼写",
     [["非 ASCII 扫描", "tools::showNonASCII()"],
      ["字符串转义", "自写脚本把中文字符串转成 \\uXXXX"],
      ["拼写检查", "spelling::spell_check_package()"],
      ["术语白名单", "inst/WORDLIST"]],
     [4.0, 12.4],
     "R/、man/、vignettes/、inst/ 非 ASCII 为 0；拼写检查 0 词。"),
    ("3.7　阶段 6：完整检查",
     [["本地检查", "设 _R_CHECK_DONTTEST_EXAMPLES_=true 后 R CMD check --no-manual"],
      ["联网检查", "R CMD check --as-cran（或 win-builder）"],
      ["每次改动都跑", "不要攒到最后"]],
     [4.0, 12.4],
     "Status: OK（0 ERROR / 0 WARNING / 0 NOTE）。"),
    ("3.8　阶段 7：发布材料",
     [["README.md", "徽章、安装方式、最小示例、模块表"],
      ["NEWS.md", "按版本倒序，每条写清改了什么、为什么"],
      ["inst/CITATION", "bibentry(..., note = version)"],
      ["cran-comments.md", "十节，无 TODO，数字与代码一致"],
      ["CI 配置", ".github/workflows/R-CMD-check.yaml，四平台矩阵"]],
     [4.0, 12.4],
     "grep TODO 为 0；所有数字与实际核对通过。"),
    ("3.9　阶段 8：CI",
     [["矩阵", "Windows release、Ubuntu release、Ubuntu devel、Ubuntu oldrel-1"],
      ["环境变量", "GITHUB_PAT、R_KEEP_PKG_SOURCE、_R_CHECK_DONTTEST_EXAMPLES_"],
      ["不要放 macOS", "免费配额拿不到 runner，会让整轮永远 queued"],
      ["加超时", "timeout-minutes: 60"]],
     [4.0, 12.4],
     "最新提交 4/4 全绿。"),
    ("3.10　阶段 9～10：提交与维护",
     [["提交", "submit.html 填表 → Submit → 点邮箱确认链接（不点等于没提交）"],
      ["等待", "自动检查几小时；人工审稿 1–3 天"],
      ["要改时", "升版本号（0.5.0 → 0.5.1），更新 NEWS 与 cran-comments，重新提交"],
      ["维护", "改代码 → roxygenise → 测试 → check → 升版本 → 更新 NEWS → push"]],
     [4.0, 12.4],
     "包出现在 CRAN，install.packages() 可用。"),
]

for title, rows, widths, gtext in stages:
    h2(title)
    table(["动作", "说明"], rows, widths=widths, font=9.5)
    gate(gtext)

# ================================================================ 4
h1("4", "模板：.Rbuildignore 与 .gitignore")
body("这两份文件的作用完全不同，不要混用：")
table(
    ["文件", "作用", "写错的后果"],
    [["`.Rbuildignore`", "决定哪些文件不进源码包（tarball）",
      "CRAN 检查报 NOTE/WARNING，甚至夹带无关文件"],
     ["`.gitignore`", "决定哪些文件不进 Git 仓库",
      "构建产物进仓库，体积膨胀、历史脏乱"]],
    widths=[3.6, 7.4, 5.4],
)

PKG = r"E:\R包开发\polycdcat"
rb_lines = [x for x in open(PKG + r"\.Rbuildignore", encoding="utf-8").read().splitlines() if x.strip()]
gi_lines = [x for x in open(PKG + r"\.gitignore", encoding="utf-8").read().splitlines() if x.strip()]

h2(f"4.1　.Rbuildignore（本项目实际使用，共 {len(rb_lines)} 条）")
code(rb_lines)
body("规则：新增任何“不进包”的目录或文件，立刻在这里加一行，"
     "并重跑 build 检查 tarball 内容。", size=9.5, color=GREY)

h2(f"4.2　.gitignore（共 {len(gi_lines)} 行）")
code(gi_lines)

h1("5", "质量闸门总表")
body("提交前逐项打勾。任何一项不通过，都不要提交。")
table(
    ["#", "检查项", "命令 / 方法", "期望"],
    [
        ["1", "R CMD check", "含 _R_CHECK_DONTTEST_EXAMPLES_", "Status: OK"],
        ["2", "单元测试", "testthat::test_local()", "0 failure"],
        ["3", "模块隔离", "Rscript tools/check-modules.R", "无越界"],
        ["4", "非 ASCII", "tools::showNonASCII()", "0"],
        ["5", "拼写", "spelling::spell_check_package()", "0 词"],
        ["6", "示例可跑", "Rd2ex + source", "全部 OK"],
        ["7", "vignette", "R CMD build", "全部生成"],
        ["8", "PDF 手册", "R CMD Rd2pdf", "无 LaTeX 错误"],
        ["9", "tarball 内容", "untar(list = TRUE)", "无 docs/scripts/.github"],
        ["10", "数字一致", "脚本核对", "导出/Rd/断言/测试文件全对"],
        ["11", "TODO 清零", "grep TODO", "0"],
        ["12", "CI", "GitHub Actions", "4/4 全绿"],
        ["13", "Git 同步", "git ls-remote", "本地 = 远程"],
    ],
    widths=[1.0, 3.7, 6.5, 5.2],
    font=9,
)

# ================================================================ 6
h1("6", "反模式清单")
body("这些是本次真实踩过的坑，每条都造成了可见损失。")
table(
    ["反模式", "后果", "正确做法"],
    [
        ["手改 man/*.Rd", "下次 roxygenise 丢失修改", "只改 #' 注释"],
        ["用 !duplicated() 给整个文件去重", "476 行的文件被砍成 302 行，内容丢失", "逐行处理，先备份"],
        ["在中文路径下跑 Rd2pdf", "直接崩溃", "复制到 ASCII 临时目录"],
        ["用 Compress-Archive 打 Windows 包", "条目用反斜杠，zip 非法", ".NET ZipArchive + 正斜杠"],
        ["改完文档不重跑 check", "NOTE 悄悄出现", "每次改完必跑"],
        ["cran-comments 里留 TODO", "审稿人看到占位符直接退回", "提交前 grep TODO"],
        ["断网机器上跑 --as-cran", "read.dcf 报错", "断网用普通 check"],
        ["CI 矩阵里放 macOS", "整轮永远 queued，看不到结果", "删掉，CRAN 自己会跑"],
    ],
    widths=[5.6, 6.0, 4.8],
    font=9,
)

# ================================================================ 7
h1("7", "时间与人力分配")
table(
    ["阶段", "占比", "说明"],
    [
        ["编码", "35%", "4 个模块，约 4 700 行代码"],
        ["文档", "30%", "133 个 Rd，18 978 行 roxygen"],
        ["测试", "10%", "2 588 条断言"],
        ["手册与英文化", "10%", "PDF/HTML、ASCII、拼写"],
        ["检查与修错", "10%", "check 反复"],
        ["CI 与提交", "5%", "GitHub 与 CRAN"],
    ],
    widths=[4.2, 2.4, 9.8],
)
body("最大教训：文档不是“最后补”，而是写代码时同步写 #'。"
     "否则返工量翻倍——本项目后期重写全部 roxygen 的代价，远高于当初同步写。",
     bold=False)

# ================================================================ 8
h1("8", "可并行加速的环节")
body("同质、量大、可机械验收的工作适合并行；有依赖链的编码不适合。")
table(
    ["任务", "拆分方式", "验收方式"],
    [
        ["4 个模块的文档重写", "每模块 1 个代理", "统一规范 + roxygenise + 示例跑通"],
        ["8 个文件补注释", "每批 1–2 个文件", "去掉注释后代码逐字节不变（机器校验）"],
        ["多份研究文档转英文", "每份 1 个代理", "非 ASCII 归零 + 术语一致"],
    ],
    widths=[5.2, 4.6, 6.6],
)
h2("8.1　并行的两个前提")
bullet("一份统一的规约文档（写清风格、禁用词、格式要求），否则产出无法合并。", bold_head="统一规约：")
bullet("每个任务都要有“可以用脚本判定”的验收标准，例如“去掉注释后代码逐字节相同”、"
       "“非 ASCII 为 0”、“测试 0 失败”。不能靠“看起来没问题”。", bold_head="机械验收：")

# ================================================================ 9
h1("9", "下次开工的一页清单")
checklist = [
    "查重命名（CRAN + GitHub）",
    "建骨架 + DESCRIPTION + .Rbuildignore + .gitignore + git init",
    "定模块前缀 + 写隔离检查脚本",
    "边写代码边写 #' 文档",
    "边写函数边写测试（含错误消息断言）",
    "roxygenise → build → check（每次改动都跑）",
    "手册 + vignette",
    "ASCII 化 + 拼写",
    "README / NEWS / CITATION / cran-comments",
    "GitHub Actions（四平台，不放 macOS）",
    "全绿后提交 CRAN，点邮箱确认链接",
]
for item in checklist:
    par = doc.add_paragraph()
    pf = par.paragraph_format
    pf.space_before = Pt(0)
    pf.space_after = Pt(5)
    pf.left_indent = Cm(0.9)
    pf.first_line_indent = Cm(-0.9)
    r1 = par.add_run("□  ")
    set_run_fonts(r1, "Calibri", BODY_EA, 11, True, ACCENT)
    r2 = par.add_run(item)
    if any(k in item for k in ("查重", "骨架", "前缀", "#", "roxygenise", "手册",
                               "ASCII", "README", "GitHub", "CRAN")):
        set_run_fonts(r2, "Calibri", BODY_EA, 10.5, False, None)
    else:
        set_run_fonts(r2, "Calibri", BODY_EA, 10.5, False, None)

# ================================================================ 10
h1("10", "总结")
body("把这次的经验压缩成五条原则：")
principles = [
    ("约定用脚本强制", "模块隔离、目录边界、数字一致性，都交给脚本判定，不靠人记。"),
    ("产物用模板隔离", ".Rbuildignore 与 .gitignore 是项目的“围墙”，第一天就砌好。"),
    ("文档与代码同源", "roxygen 写注释、生成 Rd，绝不手改生成物。"),
    ("验证自动化", "check + 测试 + CI，让“能不能过”变成机器回答的问题。"),
    ("材料零占位符", "cran-comments 无 TODO、数字全对，审稿人才没有理由退回。"),
]
for i, (head, text) in enumerate(principles, 1):
    par = doc.add_paragraph()
    pf = par.paragraph_format
    pf.space_before = Pt(0)
    pf.space_after = Pt(7)
    pf.left_indent = Cm(1.1)
    pf.first_line_indent = Cm(-1.1)
    pf.line_spacing = 1.45
    r1 = par.add_run(f"{i}. ")
    set_run_fonts(r1, "Calibri", HEAD_EA, 11, True, ACCENT)
    r2 = par.add_run(head + "：")
    set_run_fonts(r2, "Calibri", HEAD_EA, 10.5, True, DARK)
    r3 = par.add_run(text)
    set_run_fonts(r3, "Calibri", BODY_EA, 10.5, False, None)

spacer(14)
body("这五条做到，剩下的只是重复执行。", bold=True, size=11.5, color=DARK)

cp = doc.core_properties
cp.title = "\u0052 \u5305\u5f00\u53d1\u590d\u76d8\u6307\u5bfc\u8bed"
cp.subject = "polycdcat 0.5.0 \u5f00\u53d1\u590d\u76d8\u4e0e\u53ef\u590d\u5236\u5de5\u4f5c\u6d41"
cp.author = "Junjie Li"
cp.keywords = "R package; CRAN; retrospective; workflow"
cp.comments = "Generated from the polycdcat 0.5.0 development session."

doc.save(OUT)
print("saved:", OUT)
