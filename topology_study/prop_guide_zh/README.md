# PROP 独立版代码手册

本页对应 `topology_study/standalone` 在 `fbe496d0` 的版本。P1.3 的 [执行脚本](https://github.com/tutu-er/Topo/blob/aa1f08ff651ee6b2f52f817ab1a65891e05fc037/topology_study/experiments/node_miqp/P1/stage1/stage1.py#L25-L26) 指定了此提交。历史对照版本 `90e65e09` 与之共享同一份独立版代码。

## 打开网页

在包含该提交的 Git 仓库根目录用 Python 3.10 或更新版本运行

```shell
python topology_study/prop_guide_zh/build.py
```

直接打开同目录生成的 `index.html`。这个单文件包含 35 个 Python 文件的源码与函数索引，可离线阅读。按 Ctrl + K 搜索主题、函数或字段，点击绿色代码标签查看对应行。外部记录链接指向 GitHub。

建议先看主调用链、文件与调用关系，再按小时跟踪读数，最后并排检查内存对象和默认 JSON。第 8 章列出代码核查与已知问题。历史求解数据、静态检查和界面教学示例分别标明。

## 维护与检查

- `guide.html` 存正文，`guide.js` 管交互和检索，`guide.css` 管排版。
- `build.py` 从固定 Git 对象读取源码，用 Python 语法树构造定义索引，并检查本地模块路径、源码引用行范围。只使用标准库和 Git。网页构建不导入研究程序，不读取负荷池或求解结果。
- `[[alg2:103-134|DUAL]]` 在页面中打开 `alg2.py` 第 103 至 134 行。更换版本时应同步核对固定提交、目录对象、方法解释与行号。
- 若已安装 Node.js、Playwright 和 Chromium，可在构建后运行 `node topology_study/prop_guide_zh/check.cjs`。允许通过环境变量 `CHROME_BIN` 指向本机 Chrome。脚本仅测试网页，在离线浏览器环境核对 9 章、5 种视口、六表示例的 64 种选择、金额与阈值、搜索、源码定位和导航。

生成的 HTML 包含可从仓库重建的源码副本，未纳入版本控制。

## 探测日的交互导读

[第六天逐小时调用与数据流](probe_day/README.md) 以 M2p 为例，对比跳过求解、求解后空单和成交，提供源码定位、分支核对与可选的 BookmarkAI 隔离导入。
