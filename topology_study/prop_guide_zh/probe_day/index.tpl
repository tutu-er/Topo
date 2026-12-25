<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PROP 源码导读 V3 · 从量测到拓扑</title>
<style>/*STYLE*/</style>
</head>
<body>
<header><div class="wrap between">
  <div class="brand"><svg width="32" height="32" viewBox="0 0 32 32" aria-hidden="true"><rect width="32" height="32" rx="9" fill="#106b59"/><path d="M8 8v15m0-9h15v9M16 14v9" stroke="#ecfff6" stroke-width="1.6" fill="none"/><g fill="#d5f5a1"><circle cx="8" cy="8" r="2.6"/><circle cx="8" cy="23" r="2.6"/><circle cx="16" cy="23" r="2.6"/><circle cx="23" cy="23" r="2.6"/></g></svg>
  PROP <span>源码导读</span><small>V3</small></div>
  <div class="flex"><button class="outline" id="searchBtn">查找代码 <kbd>/</kbd></button><button id="checks">修复与核验 ↗</button></div>
</div></header>
<main class="wrap">
  <div id="chapters" aria-label="完整运行路径"></div>
  <div id="walk" hidden></div>
  <div id="hourView">
  <section class="heading between"><div>
    <div class="over">M2p_1 &nbsp; / &nbsp; 第 6 天 &nbsp; · &nbsp; 5 + 1 &nbsp; / &nbsp; 路径示意</div>
    <h1>从 120 行量测到日终选树</h1>
    <p>逐小时看代码怎样判断是否采购、更新电池状态，再把读数交给下一轮辨识。</p>
  </div><div class="hour">
    <div class="between"><label for="h" id="hourLabel"></label><strong id="counter"></strong></div>
    <div class="flex"><button id="earlier" aria-label="前一小时">−</button><input id="h" type="range" min="0" max="23" value="0" step="1"><button id="later" aria-label="后一小时">+</button></div>
  </div></section>
  <section class="cases"><div class="between">
    <div id="routes" class="seg"></div>
    <button id="compare">对比三条路径 ↗</button>
  </div><p id="hint"></p></section>
  <div class="grid">
    <section class="board">
      <nav id="tabs" aria-label="视图"></nav>
      <div id="body"></div>
    </section>
    <section id="detail" class="board" aria-label="步骤说明和源代码"></section>
  </div>
  </div>
  <footer class="between"><span>离线导读 · 页面不运行优化器，示例分支由读者选择</span><span id="version"></span></footer>
</main>
<dialog id="dialog">
 <div class="bar between"><h2 id="dialogName"></h2><button id="close">关闭 ×</button></div>
 <div id="content"></div>
</dialog>
<script>const D=/*DATA*/;
/*CHAPTERS*/
/*SCRIPT*/</script>
</body></html>
