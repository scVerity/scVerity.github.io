(function () {
  function mountLangSwitch() {
    var path = window.location.pathname || "/";
    var isEn = (path === "/en" || path.indexOf("/en/") === 0);
    var targetPath = isEn
      ? (path.replace(/^\/en(?=\/|$)/, "") || "/")
      : ("/en" + (path.charAt(0) === "/" ? path : "/" + path));
    var container = document.querySelector(".article-header-buttons");
    if (!container || container.querySelector(".scv-lang-btn")) return;
    var btn = document.createElement("a");
    btn.className = "scv-lang-btn";
    btn.href = targetPath + window.location.hash;
    btn.textContent = isEn ? "中文" : "EN";
    btn.title = isEn ? "中文" : "English";
    container.insertBefore(btn, container.firstChild);
  }
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", mountLangSwitch);
  } else {
    mountLangSwitch();
  }
})();
