/**
 * BaseModal Component
 *
 * A reusable, accessible modal dialog:
 * - role="dialog", aria-modal and aria-labelledby (the title).
 * - Opening focus: the field with `autoFocus`, else the first focusable
 *   element in the body, else the dialog itself; never the close button.
 * - Tab and Shift+Tab wrap inside the dialog. The key listener is on the
 *   document, so focus that slipped out is pulled back in.
 * - Closing hands focus back to the element that had it before the dialog
 *   opened, if that element is still on the page.
 * - Stacked dialogs (a confirm opened from an editor): only the top one
 *   answers Escape and keeps focus.
 * - Scroll lock follows the stack of open dialogs: the first to open locks
 *   the page and the last to close restores the previous overflow value, in
 *   whatever order they close.
 * - A backdrop click closes it only when the press and the release were both
 *   on the backdrop, so a text selection dragged out of a field does not.
 *
 * Required CSS: Import modal.css or add modal classes to components.css
 *
 * @example
 * ```tsx
 * <BaseModal
 *   isOpen={showModal}
 *   onClose={() => setShowModal(false)}
 *   title="Edit Item"
 *   size="md"
 * >
 *   <form onSubmit={handleSubmit}>
 *     <div className="form-group">
 *       <label className="form-label">Name</label>
 *       <input className="form-input" type="text" />
 *     </div>
 *     <BaseModal.Footer>
 *       <button type="button" className="btn btn--secondary" onClick={onClose}>
 *         Cancel
 *       </button>
 *       <button type="submit" className="btn btn--primary">
 *         Save
 *       </button>
 *     </BaseModal.Footer>
 *   </form>
 * </BaseModal>
 * ```
 */

import { useEffect, useId, useLayoutEffect, useRef, useState } from 'react';
import type { ReactNode } from 'react';

interface BaseModalProps {
  /** Whether the modal is visible */
  isOpen: boolean;
  /** Callback when modal should close */
  onClose: () => void;
  /** Modal title displayed in header */
  title: string;
  /** Modal width: sm (400px), md (560px), lg (720px) */
  size?: 'sm' | 'md' | 'lg';
  /** Modal content */
  children: ReactNode;
}

const FOCUSABLE =
  'a[href], button:not([disabled]), input:not([disabled]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"])';

/** Ids of the open modals, oldest first. Only the last one handles keys. */
const openStack: string[] = [];
const isTop = (id: string) => openStack[openStack.length - 1] === id;
/** The page's overflow before the first modal opened. */
let pageOverflow = '';
/** The element that has focus now, if any. */
const focusedElement = () =>
  typeof document !== 'undefined' && document.activeElement instanceof HTMLElement
    ? document.activeElement
    : null;

export function BaseModal({
  isOpen,
  onClose,
  title,
  size = 'md',
  children
}: BaseModalProps) {
  const id = useId();
  const titleId = `${id}-title`;
  const dialogRef = useRef<HTMLDivElement>(null);
  const onCloseRef = useRef(onClose);
  useLayoutEffect(() => {
    onCloseRef.current = onClose;
  });
  const pressedOnOverlay = useRef(false);

  // Remember what had focus before the dialog opened. This runs during
  // render on purpose: by the time any effect runs, React has already moved
  // focus to the field with `autoFocus`.
  // (Kept in state, set when `isOpen` turns true: a ref must not be touched during render.)
  const [restoreTo, setRestoreTo] = useState<HTMLElement | null>(() =>
    isOpen ? focusedElement() : null
  );
  const [wasOpen, setWasOpen] = useState(isOpen);
  if (isOpen !== wasOpen) {
    setWasOpen(isOpen);
    if (isOpen) setRestoreTo(focusedElement());
  }

  useEffect(() => {
    if (!isOpen) return;
    if (openStack.length === 0) {
      pageOverflow = document.body.style.overflow;
      document.body.style.overflow = 'hidden';
    }
    openStack.push(id);

    const dialog = dialogRef.current;
    if (dialog && !dialog.contains(document.activeElement)) {
      const first = dialog.querySelector('.modal__body')?.querySelector<HTMLElement>(FOCUSABLE);
      (first ?? dialog).focus();
    }

    const onKeyDown = (e: KeyboardEvent) => {
      if (!isTop(id) || !dialogRef.current) return;
      if (e.key === 'Escape') {
        e.preventDefault();
        onCloseRef.current();
        return;
      }
      if (e.key !== 'Tab') return;
      const box = dialogRef.current;
      const items = Array.from(box.querySelectorAll<HTMLElement>(FOCUSABLE));
      if (items.length === 0) {
        e.preventDefault();
        box.focus();
        return;
      }
      const first = items[0];
      const last = items[items.length - 1];
      const active = document.activeElement;
      if (!box.contains(active)) {
        e.preventDefault();
        first.focus();
      } else if (e.shiftKey && (active === first || active === box)) {
        e.preventDefault();
        last.focus();
      } else if (!e.shiftKey && active === last) {
        e.preventDefault();
        first.focus();
      }
    };
    document.addEventListener('keydown', onKeyDown);

    return () => {
      document.removeEventListener('keydown', onKeyDown);
      const at = openStack.lastIndexOf(id);
      if (at !== -1) openStack.splice(at, 1);
      if (openStack.length === 0) document.body.style.overflow = pageOverflow;
      // Wait a moment: React StrictMode runs this cleanup and the effect
      // again at once, and then the dialog is still open.
      queueMicrotask(() => {
        if (openStack.includes(id)) return;
        if (restoreTo && restoreTo.isConnected) restoreTo.focus();
      });
    };
  }, [isOpen, id, restoreTo]);

  if (!isOpen) return null;

  return (
    <div
      className="modal-overlay"
      onMouseDown={(e) => { pressedOnOverlay.current = e.target === e.currentTarget; }}
      onMouseUp={(e) => {
        if (pressedOnOverlay.current && e.target === e.currentTarget) onClose();
        pressedOnOverlay.current = false;
      }}
    >
      <div
        ref={dialogRef}
        className={`modal modal--${size}`}
        role="dialog"
        aria-modal="true"
        aria-labelledby={titleId}
        tabIndex={-1}
      >
        <div className="modal__header">
          <h2 id={titleId} className="modal__title">{title}</h2>
          <button
            type="button"
            className="modal__close"
            onClick={onClose}
            aria-label="Close"
          >
            &times;
          </button>
        </div>
        <div className="modal__body">
          {children}
        </div>
      </div>
    </div>
  );
}

/** Footer subcomponent for consistent button layout */
BaseModal.Footer = function Footer({ children }: { children: ReactNode }) {
  return <div className="modal__footer">{children}</div>;
};

export default BaseModal;
