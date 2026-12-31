# Josephus-ring

## 研究簡介 (Research Overview)

本專案以約瑟夫環及其淘汰過程為研究對象，從特定淘汰結構出發，探索相關函數的數學性質、整數遞迴、數論結構及其延伸現象。

研究過程中，原本針對特定淘汰現象的觀察，逐步發展為對遞迴關係、進位動態及其他數學結構的探索。研究成果包含數學推導、程式計算、數值驗證，以及尚待進一步審查的猜想與問題。

本倉庫旨在保存並公開這段持續發展的研究歷程及其成果。

This project investigates the Josephus ring and its elimination processes. Starting from specific elimination structures, it explores the mathematical properties of related functions, integer recurrences, number-theoretic structures, and their extensions.

What began as observations of particular elimination phenomena gradually developed into an exploration of recurrence relations, carry dynamics, and other mathematical structures. The research includes mathematical derivations, computational results, numerical verification, as well as conjectures and questions awaiting further examination.

This repository aims to preserve and make publicly available the ongoing research process and its findings.

## AI 協作聲明 (AI Collaboration Disclosure)

本倉庫之數學推導、程式計算與文本撰寫，主要由多個大型語言模型協作完成。

研究過程中，不同 AI 模型參與了問題分析、數學推導、程式撰寫與執行、數值驗證、文本整理及交叉審查。

本專案的研究成果源自 Claude 計算出 $L(7)=88$（其中函數 $L$ 的定義詳見本倉庫內相關文件）後，進一步展開的持續探索。此後，各 AI 模型在不同階段參與研究工作，逐步形成目前的成果集合。

The mathematical derivations, computational work, and written materials in this repository were produced primarily through collaboration among multiple large language models.

Different AI models contributed to problem analysis, mathematical derivations, programming and execution, numerical verification, text organization, and cross-review.

This project grew out of further exploration following Claude's computation of $L(7)=88$ (see the repository documents for the definition of $L$). AI models subsequently contributed to the research at different stages, gradually producing the collection of findings presented here.

## 人類協作聲明 (Human Collaboration Statement)

人類作者是本專案研究問題的發起者與研究方向的引導者。

研究過程中，人類作者透過觀察、提問與持續追問，提出待探索的數學問題，提供研究方向，並要求 AI 進行推導、計算、驗證與修正。

人類作者亦參與研究成果的判斷與取捨，對不符合原始問題或既有定義的結果提出修正要求，並決定後續探索的方向。

本專案的主要數學推導、程式計算與文本撰寫主要由 AI 執行；人類作者的貢獻在於問題發起、概念引導、研究方向選擇及成果審視。

The human author initiated the research questions and guided the overall direction of the project.

Throughout the research, the human author used observations, questions, and continued inquiry to identify mathematical problems for exploration, provide research directions, and request derivations, computations, verification, and revisions from AI models.

The human author also participated in evaluating and selecting research results, requesting corrections when results did not align with the original questions or established definitions, and deciding the direction of subsequent investigations.

The main mathematical derivations, computational work, and writing in this project were primarily carried out by AI models. The human author's contributions lie in initiating questions, guiding concepts, choosing research directions, and reviewing the results.

## 研究成果與驗證立場 (Research and Verification)

本專案的內容曾經過多個 AI 模型交叉檢查，但不同模型之間的結論一致，並不等同於數學上的正式證明。

各項成果的證據程度有所不同，包含已完成的數學推導、程式計算與數值驗證，以及仍在探索或審查中的問題。

本倉庫不將計算結果、數值觀察或尚未完成的推導直接視為已證明的定理。研究內容仍可能存在尚未發現的錯誤，歡迎數學研究者及其他讀者檢視、批評與指正。

此外，由於本專案尚未進行全面性的既有文獻回顧，部分結果可能與現有數學文獻或公開資料庫（如 OEIS）中的已知結論有所重疊。本專案不主張所有內容皆為首創，若發現相關文獻或重複之處，亦歡迎提供線索與指正。

The contents of this project have undergone cross-checking by multiple AI models. However, agreement among different models does not constitute a formal mathematical proof.

The level of evidence varies across the research. It includes completed mathematical derivations, computational results and numerical verification, as well as questions that remain under exploration or review.

Computational results, numerical observations, and incomplete derivations are not presented as established theorems. The research may still contain undiscovered errors. Mathematicians and other readers are welcome to examine, critique, and correct the work.

In addition, as a comprehensive literature review has not yet been conducted, some findings in this project may overlap with existing mathematical literature or public databases (such as OEIS). This project does not claim originality or priority for all results, and pointers to related references are warmly welcomed.

## 符號說明 (Notation)

本研究初期，人類作者尚未掌握約瑟夫問題相關文獻中的慣用符號，因此部分早期文件採用了與既有文獻不同的參數記號，例如以 $(m,n)$ 表述，而非部分文獻常見的 $(n,q)$。

為保留研究過程中的原始脈絡，部分文件仍沿用早期符號。閱讀時請以各文件中的明確定義為準，並留意不同文件或文獻之間的符號對應。

During the early stages of this research, the human author was not yet familiar with the conventional notation used in the literature on the Josephus problem. As a result, some early documents adopted parameter notation that differs from established conventions, such as using $(m,n)$ instead of the commonly used $(n,q)$ found in some references.

To preserve the original context of the research, some documents retain this earlier notation. Readers should refer to the explicit definitions in each document and pay attention to the correspondence between notations used across different documents and references.

## 免責聲明 (Disclaimer)

本倉庫內容屬於探索性研究紀錄與實驗性程式計算，並非經過同行評審（Peer-Reviewed）的正式學術出版物。所有數學推導、程式碼與數值結果皆以「現狀（AS-IS）」公開提供，不對其正確性、完整性或適用性作任何明示或暗示之擔保。任何引用、使用或基於本倉庫內容進行的延伸研究與實作，其風險皆由使用者自行承擔。

This repository contains exploratory research records and experimental computational results, and does not constitute a formal peer-reviewed academic publication. All mathematical derivations, source code, and numerical outputs are provided "AS-IS" without any express or implied warranties regarding accuracy, completeness, or fitness for any purpose. Users assume all risks associated with using, citing, or building upon the materials in this repository.

## 授權條款 (License)

程式碼採用 MIT 授權（可自由使用、修改與商業化）；數學推導報告採用 CC BY 4.0 授權，歡迎驗證、完善與投稿。只要清楚保留本倉庫連結作為原始來源鏈，經獨立驗證並通過審查的成果，本人不反對後續研究者將其列為自己的發表成果。

Source code is licensed under the MIT License (free to use, modify, and commercialize); mathematical derivation reports are licensed under CC BY 4.0. Feel free to verify, extend, and submit them for publication. Provided that a link to this repository is clearly preserved as the original source/provenance, the author has no objection to subsequent researchers claiming independently verified and peer-reviewed results as their published work.

---

本文亦由 ChatGPT 與 Gemini 協助撰寫。

This README was also written with the assistance of ChatGPT and Gemini.
