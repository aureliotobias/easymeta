// Normalize Shiny errors while leaving instructional and success messages unchanged.
(() => {
  function refreshErrors() {
    document.querySelectorAll('.shiny-output-error, .shiny-notification-error .shiny-notification-content-text, pre').forEach(el => {
      const message = el.textContent.trim();
      const error = el.matches('.shiny-output-error, .shiny-notification-error .shiny-notification-content-text') || /^Error:/i.test(message);
      el.classList.toggle('app-error', error && message.length > 0);
      if (error && message && !/^Error:/i.test(message)) el.prepend(document.createTextNode('Error: '));
    });
  }
  function start() {
    refreshErrors();
    new MutationObserver(refreshErrors).observe(document.body, { childList: true, subtree: true, characterData: true });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start);
  else start();
})();
