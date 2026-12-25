(function () {
  function mountLangSwitch() {
    var path = window.location.pathname || "/";
    var isEn = (path === "/en" || path.indexOf("/en/") === 0);
    var targetPath, label, title;
    if (isEn) {
      targetPath = path.replace(/^\/en(?=\/|$)/, "") || "/";
      label = "🌐 中文版";
      title = "切换到对应中文页面 (Switch to Chinese)";
    } else {
      targetPath = "/en" + (path.charAt(0) === "/" ? path : "/" + path);
      label = "🌐 English";
      title = "Switch to corresponding English page (切换至英文版)";
    }
    var container = document.querySelector(".article-header-buttons");
    if (!container || container.querySelector(".scv-lang-btn")) return;
    var btn = document.createElement("a");
    btn.className = "scv-lang-btn";
    btn.href = targetPath + window.location.hash;
    btn.title = title;
    btn.textContent = label;
    container.insertBefore(btn, container.firstChild);
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", mountLangSwitch);
  } else {
    mountLangSwitch();
  }
})();
