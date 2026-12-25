"use strict";

// Dynamic result cards and history rows use the same pointer handling as the home page.
{
  const surfaces = [
    '.fish-hero', '.panel', '.stats > div', '.metric', '.decision-card',
    '.review-prompt', '.review-entry', '.info-callout', '.progress-panel',
    '.alignment', '.hash', '.pipeline > span', '.table-scroll', '.dropzone',
    'nav a', '.brand-symbol', '.version', '.job', '.query-button',
    '.primary', '.secondary', '.icon-button', '.text-button', '.detail-tab',
    '.review-count', '.input-modes button', 'summary',
    'input:not([type="file"])', 'textarea', 'select'
  ].join(', ');
  const canTrack = matchMedia('(any-hover: hover) and (any-pointer: fine) and (prefers-reduced-motion: no-preference)');
  const aboutPage = document.getElementById('about');
  let point = null;
  let activeSurface = null;
  let glow = null;
  let tail = null;
  let lastFrame = 0;
  let frame = 0;

  function clearSurface() {
    activeSurface?.classList.remove('ocean-hover');
    activeSurface = null;
    glow = null;
    tail = null;
    lastFrame = 0;
  }

  function stopTracking() {
    point = null;
    cancelAnimationFrame(frame);
    frame = 0;
    clearSurface();
  }

  function follow(current, target, elapsed, responseTime, maxGap) {
    const dx = target.x - current.x;
    const dy = target.y - current.y;
    const gap = Math.hypot(dx, dy);
    if (gap < .4) return target;
    // Cap the lag on fast sweeps so the color stays near the pointer.
    const remaining = Math.min(Math.exp(-elapsed / responseTime), maxGap / gap);
    return {x: target.x - dx * remaining, y: target.y - dy * remaining};
  }

  function paint(timestamp) {
    frame = 0;
    if (!point) return;

    const hit = document.elementFromPoint(point.x, point.y);
    const nextSurface = hit?.closest(surfaces);
    if (nextSurface !== activeSurface) clearSurface();
    // A marked surface stays static, while its own interactive controls can still react.
    if (!nextSurface || nextSurface.matches(':disabled, [aria-disabled="true"], [data-static-hover]')) return;

    const box = nextSurface.getBoundingClientRect();
    const target = {x: point.x - box.left, y: point.y - box.top};
    const elapsed = lastFrame ? Math.min(timestamp - lastFrame, 32) : 16;
    glow = glow ? follow(glow, target, elapsed, 95, 98) : target;
    tail = tail ? follow(tail, glow, elapsed, 170, 71) : target;
    lastFrame = timestamp;

    const trailLength = Math.hypot(glow.x - tail.x, glow.y - tail.y);
    nextSurface.style.setProperty('--ocean-x', `${glow.x}px`);
    nextSurface.style.setProperty('--ocean-y', `${glow.y}px`);
    nextSurface.style.setProperty('--ocean-tail-x', `${tail.x}px`);
    nextSurface.style.setProperty('--ocean-tail-y', `${tail.y}px`);
    nextSurface.style.setProperty('--ocean-tail-strength', String(Math.min(trailLength / 49, 1)));
    nextSurface.classList.add('ocean-reactive', 'ocean-hover');
    activeSurface = nextSurface;
    if (glow !== target || tail !== glow) schedulePaint();
    else lastFrame = 0;
  }

  function schedulePaint() {
    if (point && !frame) frame = requestAnimationFrame(paint);
  }

  document.addEventListener('pointermove', event => {
    if (!aboutPage.hidden || !canTrack.matches || event.pointerType !== 'mouse') return;
    point = {x: event.clientX, y: event.clientY};
    schedulePaint();
  }, {passive: true});
  document.addEventListener('pointerout', event => {
    if (!event.relatedTarget) stopTracking();
  }, {passive: true});
  document.addEventListener('pointercancel', stopTracking, {passive: true});
  document.addEventListener('scroll', schedulePaint, {capture: true, passive: true});
  window.addEventListener('resize', schedulePaint, {passive: true});
  window.addEventListener('hashchange', stopTracking);
  window.addEventListener('blur', stopTracking);
  canTrack.addEventListener('change', stopTracking);
}
